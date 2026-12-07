"""Typed parameter grids and safe native-CLI execution for simulation suites.

Paths contain the grid parameters in them.  Only parameters that differ from
project baselines are used in the path.

For example, if the config.toml file has a section

[genomes]
duplication = [0.1, 0.2]
loss = [0.1, 0.25]

one set of simulations for a parameter combination will reside at:

sequences/speciesparams-rep0/genomesparams-rep0/duplication-0.2/loss-0.25/sequencesparams-rep0/run/

Replicates are zero-based.  Iterating over a parameter at one level of
evolution does not change the upstream level's parameters.  So, for example,
changing only a sequence parameter never creates another species or genomes
simulation.

To avoid overwriting completed datasets, each job is guarded by a lock file and
a running-job guard.  To avoid incomplete datasets, runs are "staged" in a
temporary directory called .zombi2-work under the suite's simdir, then moved to
the final path when completed.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from dataclasses import dataclass
from functools import lru_cache
from enum import StrEnum
from urllib.parse import quote

from zombi2.cli._params import load_params_file, tomllib

ZOMBI2_SNAKEFILE = str(Path(__file__).parent / "rules" / "zombi2.smk")
ZOMBI2_EXPORT_SNAKEFILE = ZOMBI2_SNAKEFILE
ZOMBI2_COMPLETION_FLAG = ".zombi2-complete"
_RESERVED = {"help", "run", "source", "params", "flat", "force", "stream", "quiet"}


class Level(StrEnum):
    """Simulation levels, in upstream-to-downstream workflow order.

    Members are strings as well as enum values, so they work as TOML keys,
    path components, and CLI command names. Iterate over ``Level`` for the
    supported levels; use ``Level(text)`` to validate a string from outside
    Python.
    """

    SPECIES = "species"
    GENOMES = "genomes"
    SEQUENCES = "sequences"

    @property
    def predecessor(self) -> Level | None:
        """Return the preceding workflow level, or None for Species."""
        return _LEVEL_PREDECESSOR[self]


    @property
    def chain(self) -> tuple[Level, ...]:
        """Return the ordered workflow from Species through this level, inclusive."""
        predecessor = self.predecessor
        return (*predecessor.chain, self) if predecessor is not None else (self,)


_LEVEL_PREDECESSOR: dict[Level, Level | None] = {
    Level.SPECIES: None,
    Level.GENOMES: Level.SPECIES,
    Level.SEQUENCES: Level.GENOMES,
}


def load_suite_config(path: str | Path = "config.toml") -> dict:
    """Read suite TOML without Snakemake's YAML/JSON-only configfile directive."""
    with Path(path).open("rb") as handle:
        return tomllib.load(handle)


def _canonical(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
                      allow_nan=False)


def _digest(value) -> str:
    """Hash canonical JSON to create stable identifiers for suite paths and seeds."""
    return hashlib.sha256(_canonical(value).encode("utf-8")).hexdigest()


@lru_cache(maxsize=3)
def _parser(level: Level) -> argparse.ArgumentParser:
    from zombi2.cli import genomes, sequences, species

    adders = {"species": species._add_species_args, "genomes": genomes._add_genomes_args,
              "sequences": sequences._add_sequence_args}

    if level not in adders:
        raise ValueError(f"unknown simulation level {level!r}; expected {list(Level)}")

    parser = argparse.ArgumentParser(add_help=False)
    adders[level](parser)
    return parser


def _normalize(mapping: dict, context: str) -> dict:
    result = {}

    for key, value in mapping.items():
        normalized = key.replace("-", "_")

        if normalized in result:
            raise ValueError(f"{context}: duplicate parameter {normalized!r}")

        result[normalized] = value

    return result


def _validate(level: Level, values: dict, context: str) -> None:
    actions: dict[str, argparse.Action] = {}

    for action in _parser(level)._actions:
        if action.dest not in _RESERVED:
            actions.setdefault(action.dest, action)

    for key, value in values.items():
        if key not in actions:
            raise ValueError(f"{context}: unknown or workflow-controlled {level} parameter {key!r}")

        action = actions[key]

        try:
            _canonical(value)

            if isinstance(action, (argparse._StoreTrueAction, argparse._StoreFalseAction)):
                if not isinstance(value, bool):
                    raise ValueError("expected a boolean")

                continue

            if isinstance(action, argparse._AppendAction):
                if not isinstance(value, list) or not all(isinstance(v, list) for v in value):
                    raise ValueError("expected an array of arrays for a repeatable option")

                groups = value
            else:
                groups = [value]

            for group in groups:
                many = action.nargs in ("+", "*") or isinstance(action.nargs, int)

                if many:
                    items = group if isinstance(group, list) else [group]

                    if isinstance(action.nargs, int) and len(items) != action.nargs:
                        raise ValueError(f"expected an array of {action.nargs} values")

                    if action.nargs == "+" and not items:
                        raise ValueError("expected at least one value")
                else:
                    if isinstance(group, (list, dict)):
                        raise ValueError("expected a scalar")

                    items = [group]

                for item in items:
                    if isinstance(item, (dict, list)) or item is None:
                        raise ValueError("expected a TOML scalar")

                    if action.type in (int, float):
                        if isinstance(item, bool) or not isinstance(item, (int, float)):
                            raise ValueError("expected a number")

                        if action.type is int and not isinstance(item, int):
                            raise ValueError("expected an integer")

                    if isinstance(item, bool):
                        raise ValueError("expected a scalar, not a boolean")

                    if callable(action.type):
                        action.type(str(item))
                    elif not isinstance(item, str):
                        raise ValueError("expected a string")

                    if action.choices is not None and item not in action.choices:
                        raise ValueError(f"invalid choice {item!r}; choose from {list(action.choices)}")
        except (ValueError, TypeError, argparse.ArgumentTypeError) as error:
            raise ValueError(f"{context}: invalid {level}.{key}: {error}") from error

    if values.get("seed", 0) < 0:
        raise ValueError(f"{context}: seed must be nonnegative")

    if level == "species" and "n_extant" in values and "total_time" in values:
        raise ValueError(f"{context}: n_extant and total_time are mutually exclusive")


def _path_component(key: str, value) -> str:
    text = quote(_canonical(value), safe="")

    if len(text) > 100:
        text = text[:60] + "~" + _digest(value)

    return f"{key}-{text}"


def _toml_value(value) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"

    if isinstance(value, str):
        return json.dumps(value, ensure_ascii=False)

    if isinstance(value, (int, float)) and not isinstance(value, bool):
        if isinstance(value, float) and not math.isfinite(value):
            raise ValueError("nonfinite numbers are not supported")

        return repr(value)

    if isinstance(value, list):
        return "[" + ", ".join(_toml_value(item) for item in value) + "]"

    raise ValueError(f"not a TOML parameter value: {value!r}")


def write_params(path: str | Path, values: dict) -> None:
    """Write flat native --params TOML, preserving scalar and array types."""
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    content = "".join(f"{key} = {_toml_value(value)}\n" for key, value in sorted(values.items()))

    if not destination.exists() or destination.read_text(encoding="utf-8") != content:
        destination.write_text(content, encoding="utf-8")


@dataclass(frozen=True)
class SuiteJob:
    """Describe one simulation at one level, for one combination and replicate.

    This is an in-memory job description, not a running process or a config file.
    ``Suite`` creates these records when it expands the project's grids. The
    record contains no command-line flags; its parameters can be written as a
    native zombi2 ``--params`` TOML file by ``Suite.write_parameters``.

    Attributes
    ----------
    level : Level
        The command to run: ``species``, ``genomes``, or ``sequences``.
    path : str
        Relative parameter/replicate identifier, including upstream components.
        This is not the dataset directory itself; use ``Suite.output_dir`` to
        locate that directory.
    parameters : dict
        This level's baseline values merged with one grid combination, with
        hyphenated names normalized to underscores and an effective seed added
        unless explicitly supplied. Omitted settings retain their CLI defaults.
        Values remain TOML-compatible scalars and arrays, not CLI strings.
    upstream : str or None
        The preceding level's job identifier: a Species job for Genomes, or a
        Genomes job for Sequences. Species has no upstream job. Several jobs
        can share this identifier and therefore reuse the same simulation.
    """

    level: Level
    path: str
    parameters: dict
    upstream: str | None


class Suite:
    """Read a project's parameter grids and describe its simulation jobs in memory.

    Construction reads ``config.toml`` and the three project baselines,
    ``parameters/species.toml``, ``genomes.toml``, and ``sequences.toml``. It
    validates their settings, expands each grid's Cartesian product, merges
    each combination with its level's baseline, and creates ``SuiteJob`` records
    for every replicate.

    A scalar in a grid fixes one value; a list enumerates alternatives. Thus
    ``length = [500, 1000]`` creates two Sequences variants. A baseline array
    is one fixed value, while a grid of array-valued alternatives needs nested
    arrays. If any alternative differs from its baseline, that parameter appears
    in every alternative's path, including the baseline-valued one. Missing seeds
    are derived deterministically.

    The packaged Snakemake rules use this object in three separate steps:

    1. ``jobs`` and ``targets`` describe the jobs and their dependencies.
    2. ``write_parameters`` writes a job's merged values to a native
       ``--params`` TOML file, without changing the project baselines or grids.
    3. ``run_job`` invokes the existing zombi2 CLI with that file, copies
       upstream results, and publishes a protected, self-contained run.

    Parameter dictionaries and TOML files are the bridge to the existing command
    interface.

    Parameters
    ----------
    project_dir : str or pathlib.Path, optional
        Project directory containing ``parameters/``. Defaults to the current
        directory. Relative simulation paths are resolved against this directory.
    config_path : str or pathlib.Path, optional
        Suite TOML file, resolved relative to ``project_dir`` unless absolute.
        Defaults to ``config.toml``. Selecting a different config file does not
        change where this constructor looks for the project baselines.

    Examples
    --------
    Inspect a prepared project without writing anything::

        suite = Suite("my_suite")
        job = suite.jobs(Level.SPECIES)[0]
        values = job.parameters
        dataset = suite.output_dir(job.level, job.path)

    To execute directly rather than through Snakemake, first write the job's
    parameter file. Run upstream levels before their dependent jobs::

        for level in Level:
            for job in suite.jobs(level):
                suite.write_parameters(level, job.path)
                suite.run_job(level, job.path)

    Execution refuses to replace an existing dataset or a locked job. Normally
    use the generated Snakefile instead: it schedules the same steps and tracks
    which jobs have already finished.
    """

    def __init__(self, project_dir: str | Path = ".", config_path: str | Path = "config.toml"):
        self.project_dir = Path(project_dir).resolve()
        self.config_path = Path(config_path)

        if not self.config_path.is_absolute():
            self.config_path = self.project_dir / self.config_path

        config = load_suite_config(self.config_path)
        unknown = set(config) - {"suite", *Level}

        if unknown:
            raise ValueError(f"unknown suite config section(s): {', '.join(sorted(unknown))}")

        settings = config.get("suite", {})

        if not isinstance(settings, dict):
            raise ValueError("[suite] must be a table")

        unknown = set(settings) - {"simdir", *(f"{level}_reps" for level in Level)}

        if unknown:
            raise ValueError(f"unknown [suite] setting(s): {', '.join(sorted(unknown))}")

        simdir = settings.get("simdir", "simulations")

        if not isinstance(simdir, str) or not simdir.strip() or "{" in simdir or "}" in simdir:
            raise ValueError("suite.simdir must be a nonempty path without wildcard braces")

        self.simdir = Path(simdir)

        if not self.simdir.is_absolute():
            self.simdir = self.project_dir / self.simdir

        self.state_dir = self.simdir / ".zombi2"

        if (self.simdir.resolve() == self.project_dir):
            raise ValueError("suite.simdir must not overlap the project directory")

        self.state_dir /= _digest(str(self.simdir.resolve()))[:16]
        self.replicates = {}
        self.default_tomls = {}
        self.defaults = {}
        self._variants = {}
        self._jobs = {}
        parents: list[SuiteJob | None] = [None]

        for level in Level:
            count = settings.get(f"{level}_reps", 1)

            if isinstance(count, bool) or not isinstance(count, int) or count < 1:
                raise ValueError(f"suite.{level}_reps must be a positive integer")

            self.replicates[level] = count
            default_toml = self.project_dir / "parameters" / f"{level}.toml"
            self.default_tomls[level] = default_toml

            # Detect aliases before the native reader normalizes them.
            raw = load_suite_config(default_toml)
            _normalize({k: v for k, v in raw.items() if not isinstance(v, dict)}, str(default_toml))

            if isinstance(raw.get(level), dict):
                _normalize(raw[level], str(default_toml))

            valid = {a.dest for a in _parser(level)._actions} - _RESERVED
            baseline = load_params_file(str(default_toml), valid, level.value, {stage.value for stage in Level})
            _validate(level, baseline, str(default_toml))
            self.defaults[level] = baseline

            grid = config.get(level, {})

            if not isinstance(grid, dict):
                raise ValueError(f"[{level}] must be a parameter grid table")

            grid = _normalize(grid, f"[{level}]")
            keys = sorted(grid)
            alternatives = []

            for key in keys:
                values = grid[key] if isinstance(grid[key], list) else [grid[key]]

                if not values:
                    raise ValueError(f"[{level}].{key}: alternatives must not be empty")

                for value in values:
                    _validate(level, {key: value}, f"[{level}]")

                alternatives.append(values)

            path_keys = {key for key, values in zip(keys, alternatives)
                         if key not in baseline or any(value != baseline[key] for value in values)}
            variants = []
            seen = set()

            for combination in itertools.product(*alternatives):
                overrides = dict(zip(keys, combination))
                effective = {**baseline, **overrides}
                _validate(level, effective, f"[{level}] merged with baseline")
                parts = [_path_component(key, value) for key, value in overrides.items()
                         if key in path_keys]
                suffix = "/".join(parts)

                if suffix in seen:
                    raise ValueError(f"[{level}]: parameter path collision at {suffix!r}; remove duplicate alternatives")

                seen.add(suffix)
                variants.append((suffix, effective))

            self._variants[level] = variants
            jobs = {}

            for parent, (suffix, effective), rep in itertools.product(parents, variants, range(count)):
                local = f"{level}params-rep{rep}" + (f"/{suffix}" if suffix else "")
                path = f"{parent.path}/{local}" if parent else local
                parameters = dict(effective)

                if "seed" not in parameters:
                    identity = {"level": level, "replicate": rep, "parameters": parameters,
                                "upstream": parent.parameters if parent else None,
                                "upstream_path": parent.path if parent else None}
                    parameters["seed"] = int(_digest(identity)[:16], 16)

                jobs[path] = SuiteJob(level, path, parameters, parent.path if parent else None)

            self._jobs[level] = jobs
            parents = list(jobs.values())

    def jobs(self, level: Level) -> list[SuiteJob]:
        """Return all expanded combination/replicate records for ``level``.

        This only inspects the in-memory plan; it creates no files or processes.
        ``level`` is ``species``, ``genomes``, or ``sequences``.
        """
        return list(self._jobs[level].values())

    def job(self, level: Level, path: str) -> SuiteJob:
        """Look up a job by its level and relative parameter/replicate identifier.

        ``path`` must be a concrete identifier returned by ``parameter_dirs``
        or ``SuiteJob.path``, not a dataset path or an unexpanded wildcard path.
        """
        try:
            return self._jobs[level][path]
        except KeyError:
            raise ValueError(f"unknown {level} parameter/replicate path: {path!r}") from None

    def parameter_dirs(self, level: Level = Level.SEQUENCES, expanded: bool = True) -> list[str]:
        """Relative hierarchy directories, without trailing slashes.

        Unexpanded paths contain {species_rep}, {genomes_rep}, {sequences_rep}.
        """
        if expanded:
            return list(self._jobs[level])

        paths = [""]

        for stage in Level(level).chain:
            paths = [f"{prefix + '/' if prefix else ''}{stage}params-rep{{{stage}_rep}}"
                     + (f"/{suffix}" if suffix else "")
                     for prefix, (suffix, _) in itertools.product(paths, self._variants[stage])]

        return paths

    def parameter_strings(self, level: Level = Level.SEQUENCES, expanded: bool = True) -> list[str]:
        """Unambiguous single-component labels; underscores in values stay escaped."""
        return [path.replace("_", "%5F").replace("/", "_") if expanded else
                "_".join(part.replace("_", "%5F") if "params-rep{" not in part else part
                         for part in path.split("/"))
                for path in self.parameter_dirs(level, expanded)]

    def output_dir(self, level: Level, paramheirarchy: str) -> Path:
        """Return the absolute dataset directory for a job, without creating it.

        The layout is ``simdir/level/<parameter hierarchy>/run/``. A completed
        Sequences dataset contains all three levels and its ``run.zombi2`` report.
        """
        self.job(level, paramheirarchy)
        return self.simdir / level / paramheirarchy / "run"

    def targets(self, level: Level = Level.SEQUENCES) -> list[str]:
        """Return absolute completion-marker paths for Snakemake rule inputs.

        These are scheduling targets, not CLI arguments. The corresponding
        datasets are located with ``output_dir``; nothing is created here.
        """
        return [str(self.output_dir(level, path) / ZOMBI2_COMPLETION_FLAG)
                for path in self.parameter_dirs(level)]

    def parameter_file(self, level: Level, path: str) -> Path:
        """Locate a job's generated ``--params`` TOML file without writing it."""
        self.job(level, path)
        return self.state_dir / "parameters" / level / f"{path}.toml"

    def log_file(self, level: Level, path: str) -> Path:
        """Locate the execution log that will capture the CLI's stdout and stderr."""
        self.job(level, path)
        return self.state_dir / "logs" / level / f"{path}.log"

    def lock_file(self, level: Level, path: str) -> Path:
        """Locate the successful-run lock used to prevent dataset replacement."""
        self.job(level, path)
        return self.state_dir / "locks" / level / f"{_digest(path)}.lock"

    def upstream_target(self, level: Level, path: str) -> list[str]:
        """Return the parent job's completion marker, or an empty list for Species.

        Snakemake uses this dependency to schedule the shared upstream simulation
        before this job. This method neither schedules nor executes it itself.
        """
        job = self.job(level, path)

        upstream_level = job.level.predecessor

        if job.upstream is None or upstream_level is None:
            return []

        return [str(self.output_dir(upstream_level, job.upstream) / ZOMBI2_COMPLETION_FLAG)]

    def write_parameters(self, level: Level, path: str, destination: str | Path | None = None) -> None:
        """Write one job's baseline-plus-grid values and seed as flat TOML.

        By default write to ``parameter_file(level, path)``; ``destination``
        selects another file. Parent directories are created as needed. The
        result can be passed to ``zombi2 <level> DIR --params FILE``. This does
        not modify the baseline files or config.toml and does not run zombi2.
        """
        write_params(destination or self.parameter_file(level, path), self.job(level, path).parameters)

    def run_job(self, level: Level, path: str) -> None:
        """Execute one job through the native CLI and publish its completed dataset.

        Call ``write_parameters(level, path)`` first! Any upstream job must
        already have completed: the CLI reads it through ``--from`` and the
        published output links to its level directories.
        It invokes the equivalent of
        ``zombi2 <level> STAGING --params FILE --quiet`` with the current Python
        interpreter and captures stdout/stderr in ``log_file(level, path)``.

        The simulation runs in an isolated staging directory. On
        success its results move to ``output_dir(level, path)``, with a refreshed
        report, effective parameter copies in ``.suite/``, a successful-run lock,
        and a completion marker. It returns no command or simulation result.

        Existing data, a successful-run lock, or an active-job guard cause a
        ``FileExistsError`` rather than replacement. A nonzero CLI exit raises
        ``RuntimeError`` pointing to the execution log. Staging and this call's
        active-job guard are cleaned up on exit. Only completion flags are
        Snakemake outputs, so forced execution cannot delete a protected dataset
        before this method checks its lock.
        """
        job = self.job(level, path)
        output = self.output_dir(level, path)
        lock = self.lock_file(level, path)

        if lock.exists() or (output.exists() and (not output.is_dir() or any(output.iterdir()))):
            raise FileExistsError(
                f"refusing to replace completed/existing {level} dataset {output}; "
                f"choose a new suite.simdir, or explicitly remove BOTH {output} and {lock} to rerun")

        lock.parent.mkdir(parents=True, exist_ok=True)
        running = lock.with_suffix(".running")

        try:
            descriptor = os.open(running, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
            os.close(descriptor)
        except FileExistsError:
            raise FileExistsError(f"job already running (or interrupted): {running}; "
                                  "remove this guard only after checking no job is active") from None

        # Stage on the destination filesystem so publishing also works on mounted simdirs.
        staging = self.simdir / ".zombi2-work" / level / _digest(path)
        log = self.log_file(level, path)

        try:
            if staging.exists():
                shutil.rmtree(staging)

            parent_level = job.level.predecessor
            upstream = None

            if job.upstream is not None and parent_level is not None:
                upstream = self.output_dir(parent_level, job.upstream)
            staging.mkdir(parents=True)

            if upstream is not None:
                upstream_suite = upstream / ".suite"

                if upstream_suite.is_dir():
                    shutil.copytree(upstream_suite, staging / ".suite")

            params = self.parameter_file(level, path)
            self.write_parameters(level, path, staging / ".suite" / f"{level}.toml")
            log.parent.mkdir(parents=True, exist_ok=True)
            command = [sys.executable, "-m", "zombi2.cli.main", level, str(staging),
                       "--params", str(params), "--quiet"]

            if upstream is not None:
                command.extend(("--from", str(upstream)))

            with log.open("w", encoding="utf-8") as handle:
                handle.write(f"command: {command!r}\n")
                handle.flush()
                result = subprocess.run(command, cwd=self.project_dir, stdout=handle,
                                        stderr=subprocess.STDOUT, check=False)

            if result.returncode:
                raise RuntimeError(f"zombi2 {level} failed (exit {result.returncode}); see {log}")

            if upstream is not None:
                for inherited_level in job.level.chain[:-1]:
                    inherited = staging / inherited_level
                    if inherited.is_symlink() or inherited.is_file():
                        inherited.unlink()
                    elif inherited.exists():
                        shutil.rmtree(inherited)
                    target = (upstream / inherited_level).resolve(strict=True)
                    inherited.symlink_to(
                        os.path.relpath(target, start=output),
                        target_is_directory=True,
                    )

            output.parent.mkdir(parents=True, exist_ok=True)

            # Snakemake creates an output marker's parent before invoking the rule.
            if output.exists():
                output.rmdir()

            staging.rename(output)
            from zombi2._runtime.report import write_run_report

            write_run_report(str(output))
            lock.write_text(_canonical({"level": level, "path": path, "parameters": job.parameters}) + "\n",
                            encoding="utf-8")
            (output / ZOMBI2_COMPLETION_FLAG).write_text("complete\n", encoding="utf-8")
        finally:
            if staging.exists():
                shutil.rmtree(staging)

            running.unlink(missing_ok=True)


def build_all_zombi2_targets(suite: Suite | None = None, level: Level = Level.SEQUENCES) -> list[str]:
    """Expanded completion targets, usable from independent downstream Snakefiles."""
    return (suite or Suite()).targets(level)
