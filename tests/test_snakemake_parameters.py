"""Core suite expansion, native parameter typing, and dataset protection."""
from __future__ import annotations

from enum import StrEnum
import hashlib
import os
from pathlib import Path
import shutil

import pytest

from zombi2.snakemake.parameters import (
    Level, Suite, ZOMBI2_COMPLETION_FLAG, ZOMBI2_EXPORT_SNAKEFILE, ZOMBI2_SNAKEFILE,
    build_all_zombi2_targets, load_suite_config, write_params,
)


def project(path, *, config=None, species=None, genomes=None, sequences=None):
    path.mkdir(exist_ok=True)
    (path / "parameters").mkdir(exist_ok=True)
    (path / "config.toml").write_text(config or "[suite]\n", encoding="utf-8")
    defaults = {
        "species": species or {"birth": 1.0, "n_extant": 3},
        "genomes": genomes or {"resolution": "family", "initial_families": 2,
                                "duplication": 0.0, "transfer": 0.0, "loss": 0.0,
                                "origination": 0.0},
        "sequences": sequences or {"model": "jc69", "length": 12},
    }

    for level, values in defaults.items():
        write_params(path / "parameters" / f"{level}.toml", values)

    return Suite(path)


def test_levels_are_ordered_string_enums(tmp_path):
    assert issubclass(Level, StrEnum)
    assert list(Level) == [Level.SPECIES, Level.GENOMES, Level.SEQUENCES]
    assert Level("genomes") is Level.GENOMES
    assert Level.SPECIES.predecessor is None
    assert Level.GENOMES.predecessor is Level.SPECIES
    assert Level.SEQUENCES.predecessor is Level.GENOMES
    assert Level.SPECIES.chain == (Level.SPECIES,)
    assert Level.GENOMES.chain == (Level.SPECIES, Level.GENOMES)
    assert Level.SEQUENCES.chain == tuple(Level)
    assert str(Level.SPECIES) == "species"
    assert f"{Level.SEQUENCES}" == "sequences"

    with pytest.raises(ValueError):
        Level("traits")

    suite = project(tmp_path)

    for level in Level:
        job = suite.jobs(level)[0]
        assert job.level is level
        assert suite.job(level, job.path) is job
        assert suite.parameter_dirs(level) == suite.parameter_dirs(level.value)
        assert suite.targets(level) == suite.targets(level.value)

    assert suite.targets() == suite.targets(Level.SEQUENCES)


def test_packaged_includes_are_real_and_helpers_need_no_snakemake():
    assert Path(ZOMBI2_SNAKEFILE).is_file()
    assert Path(ZOMBI2_EXPORT_SNAKEFILE).is_file()


def test_hierarchical_replicates_and_default_paths(tmp_path):
    suite = project(tmp_path, config="""[suite]
species_reps=2
genomes_reps=3
sequences_reps=2
[species]
birth=[1.0,2.0]
[genomes]
loss=[0.0,0.1]
[sequences]
length=[12,24]
""")
    assert [len(suite.jobs(level)) for level in ("species", "genomes", "sequences")] == [4, 24, 96]
    assert "speciesparams-rep0/birth-1.0" in suite.parameter_dirs("species")
    assert "speciesparams-rep0/birth-2.0" in suite.parameter_dirs("species")
    assert len(suite.parameter_dirs("sequences", expanded=False)) == 8
    assert "{species_rep}" in suite.parameter_dirs(expanded=False)[0]
    assert "{genomes_rep}" in suite.parameter_dirs(expanded=False)[0]
    assert "{sequences_rep}" in suite.parameter_dirs(expanded=False)[0]
    assert all(p.endswith(ZOMBI2_COMPLETION_FLAG) for p in build_all_zombi2_targets(suite))
    assert len(set(suite.parameter_strings())) == 96
    assert all("/" not in s for s in suite.parameter_strings())
    assert "{species_rep}" in suite.parameter_strings(expanded=False)[0]


def test_empty_grids_have_no_placeholder_directories(tmp_path):
    suite = project(tmp_path)
    path = "speciesparams-rep0/genomesparams-rep0/sequencesparams-rep0"
    wildcard_path = ("speciesparams-rep{species_rep}/genomesparams-rep{genomes_rep}/"
                     "sequencesparams-rep{sequences_rep}")
    assert suite.parameter_dirs() == [path]
    assert suite.parameter_dirs(expanded=False) == [wildcard_path]
    assert suite.output_dir("sequences", path) == suite.simdir / "sequences" / path / "run"
    assert suite.parameter_strings() == [path.replace("/", "_")]
    assert suite.parameter_strings(expanded=False) == [wildcard_path.replace("/", "_")]


def test_mixed_grid_names_all_values_including_baseline(tmp_path):
    suite = project(tmp_path, genomes={"duplication": 0.2, "loss": 0.25}, config='''[genomes]
duplication = [0.1, 0.2]
loss = 0.25
''')
    paths = suite.parameter_dirs("genomes")
    assert paths == [
        "speciesparams-rep0/genomesparams-rep0/duplication-0.1",
        "speciesparams-rep0/genomesparams-rep0/duplication-0.2",
    ]
    assert suite.parameter_dirs("genomes", expanded=False) == [
        "speciesparams-rep{species_rep}/genomesparams-rep{genomes_rep}/duplication-0.1",
        "speciesparams-rep{species_rep}/genomesparams-rep{genomes_rep}/duplication-0.2",
    ]


def test_baseline_only_grid_omits_parameter_components(tmp_path):
    suite = project(tmp_path, config='''[species]
birth = [1.0]
n-extant = 3
''')
    assert suite.parameter_dirs("species") == ["speciesparams-rep0"]


def test_baseline_arrays_fixed_grid_nested_arrays_are_alternatives(tmp_path):
    suite = project(tmp_path, sequences={"model": "gtr", "frequencies": [0.3, 0.2, 0.2, 0.3]},
                    config="""[sequences]
length=[12,24]
frequencies=[[0.25,0.25,0.25,0.25],[0.3,0.2,0.2,0.3]]
""")
    assert len(suite.jobs("sequences")) == 4
    assert {tuple(job.parameters["frequencies"]) for job in suite.jobs("sequences")} == {
        (0.25, 0.25, 0.25, 0.25), (0.3, 0.2, 0.2, 0.3)}

    for job in suite.jobs("sequences"):
        suite.write_parameters("sequences", job.path)
        assert load_suite_config(suite.parameter_file("sequences", job.path)) == job.parameters


def test_stable_order_safe_paths_and_type_preservation(tmp_path):
    expression = "PerLineage(1.0).changing_at({0: 1.0, 3: 0.3})"
    suite = project(tmp_path, config=f'''[species]
birth = ["{expression}"]
[genomes]
tip-fates = "a folder/with-hyphens_and_underscores.tsv"
''')
    path = suite.parameter_dirs("genomes")[0]
    assert "{" not in path and "}" not in path and " " not in path
    assert "%2F" in path
    job = suite.jobs("species")[0]
    suite.write_parameters("species", job.path)
    assert load_suite_config(suite.parameter_file("species", job.path))["birth"] == expression
    (tmp_path / "config.toml").write_text('''[species]
sampling=0.5
death=0.2
''', encoding="utf-8")
    first = Suite(tmp_path).parameter_dirs("species")
    (tmp_path / "config.toml").write_text('''[species]
death=0.2
sampling=0.5
''', encoding="utf-8")
    assert Suite(tmp_path).parameter_dirs("species") == first


def test_seed_determinism_upstream_reuse_and_explicit_override(tmp_path):
    suite = project(tmp_path, config="""[suite]
species_reps=2
sequences_reps=2
[sequences]
length=[12,24]
""")
    again = Suite(tmp_path)
    assert suite.jobs("sequences") == again.jobs("sequences")

    for level in ("species", "genomes", "sequences"):
        seeds = [j.parameters["seed"] for j in suite.jobs(level)]
        assert len(seeds) == len(set(seeds))

    old_species = suite.jobs("species")
    (tmp_path / "config.toml").write_text("""[suite]
species_reps=2
sequences_reps=4
[sequences]
length=[36,48]
seed=7
""", encoding="utf-8")
    updated = Suite(tmp_path)
    assert updated.jobs("species") == old_species
    assert {j.parameters["seed"] for j in updated.jobs("sequences")} == {7}


@pytest.mark.parametrize("config, message", [
    ("[suite]\nspecies_reps=0\n", "positive integer"),
    ("[suite]\nspecies_reps=true\n", "positive integer"),
    ("[suite]\ngenomes_reps=1.5\n", "positive integer"),
    ("[suite]\nsimdir=''\n", "nonempty path"),
    ("[suite]\nsimdir='.'\n", "must not overlap"),
    ("[suite]\nunknown=1\n", "unknown"),
    ("[speces]\nbirth=1\n", "unknown"),
    ("[species]\nbirth=[]\n", "empty"),
    ("[species]\nbirth=[1.0,1.0]\n", "collision"),
    ("[species]\nn_extant=3\nn-extant=4\n", "duplicate"),
    ("[species]\nforce=true\n", "workflow-controlled"),
    ("[species]\nseed=-1\n", "nonnegative"),
    ("[species]\nsampling=true\n", "number"),
    ("[species]\nn-extant=2.5\n", "integer"),
    ("[species]\nbirth='BadRate(1)'\n", "invalid"),
    ("[species]\ntotal-time=1\n", "mutually exclusive"),
    ("[genomes]\nresolution='bad'\n", "invalid choice"),
    ("[sequences]\nmodel='bad'\n", "invalid choice"),
    ("[sequences]\nfrequencies=[0.25,0.25,0.25,0.25]\n", "array of 4"),
    ("[sequences]\nwrite=[['bad']]\n", "invalid choice"),
])
def test_invalid_config(tmp_path, config, message):
    with pytest.raises(ValueError, match=message):
        project(tmp_path, config=config)


def test_new_simulation_root_has_independent_locks(tmp_path):
    suite = project(tmp_path)
    job = suite.jobs("species")[0]
    lock = suite.lock_file("species", job.path)
    lock.parent.mkdir(parents=True)
    lock.write_text("completed", encoding="utf-8")
    (tmp_path / "config.toml").write_text('[suite]\nsimdir="another root"\n', encoding="utf-8")
    updated = Suite(tmp_path)
    assert updated.jobs("species") == suite.jobs("species")
    assert updated.lock_file("species", job.path) != lock
    assert not updated.lock_file("species", job.path).exists()


def test_unknown_baseline_and_duplicate_aliases(tmp_path):
    with pytest.raises(ValueError, match="unknown parameter"):
        project(tmp_path, species={"birth": 1.0, "birht": 2.0})

    (tmp_path / "parameters" / "species.toml").write_text(
        "n_extant=3\nn-extant=4\n", encoding="utf-8")

    with pytest.raises(ValueError, match="duplicate"):
        Suite(tmp_path)


def test_parameter_writer_unicode_arrays_booleans_and_unchanged_mtime(tmp_path):
    values = {"name": "α / 🧬 \\ \" quoted", "nested": [[1, 2.0], [3, 4]], "flag": True}
    path = tmp_path / "parameters.toml"
    write_params(path, values)
    timestamp = path.stat().st_mtime_ns
    assert load_suite_config(path) == values
    write_params(path, values)
    assert path.stat().st_mtime_ns == timestamp


def test_native_pipeline_links_upstream_and_reruns_preserve_data(tmp_path, monkeypatch):
    # Subprocesses must resolve this checkout even though their cwd is the project.
    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1]))
    project_dir = tmp_path / "project"
    suite = project(project_dir)

    for level in ("species", "genomes", "sequences"):
        job = suite.jobs(level)[0]
        suite.write_parameters(level, job.path)
        suite.run_job(level, job.path)
        output = suite.output_dir(level, job.path)
        assert (output / ZOMBI2_COMPLETION_FLAG).is_file()
        assert (output / "run.zombi2").is_file()
        assert suite.lock_file(level, job.path).is_file()
        assert not suite.lock_file(level, job.path).with_suffix(".running").exists()

    genomes = suite.output_dir("genomes", suite.jobs("genomes")[0].path)
    genomes_command = suite.log_file("genomes", suite.jobs("genomes")[0].path).read_text(
        encoding="utf-8"
    ).splitlines()[0]
    assert "--from" in genomes_command
    assert str(suite.output_dir("species", suite.jobs("species")[0].path)) in genomes_command
    assert (genomes / "species").is_symlink()
    assert not Path(os.readlink(genomes / "species")).is_absolute()
    assert (genomes / "species").resolve() == (
        suite.output_dir("species", suite.jobs("species")[0].path) / "species"
    ).resolve()

    final = suite.output_dir("sequences", suite.jobs("sequences")[0].path)
    sequences_command = suite.log_file("sequences", suite.jobs("sequences")[0].path).read_text(
        encoding="utf-8"
    ).splitlines()[0]
    assert "--from" in sequences_command
    assert str(genomes) in sequences_command
    assert all((final / level).is_dir() for level in ("species", "genomes", "sequences"))
    assert all((final / level).is_symlink() for level in ("species", "genomes"))
    assert all(not Path(os.readlink(final / level)).is_absolute()
               for level in ("species", "genomes"))
    assert (final / "species").resolve() == (genomes / "species").resolve()
    assert (final / "genomes").resolve() == (genomes / "genomes").resolve()
    assert all((final / ".suite" / f"{level}.toml").is_file()
               for level in ("species", "genomes", "sequences"))
    final_job = suite.jobs("sequences")[0]
    marker = final / ZOMBI2_COMPLETION_FLAG
    marker.unlink()  # Snakemake deletes declared outputs before forced execution.
    hashes = {str(p.relative_to(final)): hashlib.sha256(p.read_bytes()).hexdigest()
              for p in final.rglob("*") if p.is_file()}

    with pytest.raises(FileExistsError, match="refusing to replace"):
        suite.run_job("sequences", final_job.path)

    assert hashes == {str(p.relative_to(final)): hashlib.sha256(p.read_bytes()).hexdigest()
                      for p in final.rglob("*") if p.is_file()}

    moved_project = tmp_path / "moved-project"
    shutil.move(project_dir, moved_project)
    moved_suite = Suite(moved_project)
    moved_genomes = moved_suite.output_dir("genomes", moved_suite.jobs("genomes")[0].path)
    moved_final = moved_suite.output_dir("sequences", moved_suite.jobs("sequences")[0].path)
    assert (moved_genomes / "species").is_dir()
    assert all((moved_final / level).is_dir() for level in ("species", "genomes"))


def test_preexisting_output_and_active_lock_refused(tmp_path):
    suite = project(tmp_path)
    job = suite.jobs("species")[0]
    output = suite.output_dir("species", job.path)
    output.mkdir(parents=True)
    (output / "existing.txt").write_text("keep this dataset", encoding="utf-8")

    with pytest.raises(FileExistsError, match="refusing to replace"):
        suite.run_job("species", job.path)

    assert (output / "existing.txt").read_text(encoding="utf-8") == "keep this dataset"
    (output / "existing.txt").unlink()
    output.rmdir()
    guard = suite.lock_file("species", job.path).with_suffix(".running")
    guard.parent.mkdir(parents=True)
    guard.write_text("active", encoding="utf-8")

    with pytest.raises(FileExistsError, match="job already running"):
        suite.run_job("species", job.path)

    assert guard.read_text(encoding="utf-8") == "active"


def test_cli_failure_cleans_staging_and_does_not_create_success_lock(tmp_path, monkeypatch):
    suite = project(tmp_path)
    job = suite.jobs("species")[0]
    suite.write_parameters("species", job.path)

    class Failed:
        returncode = 2

    monkeypatch.setattr("zombi2.snakemake.parameters.subprocess.run", lambda *a, **k: Failed())

    with pytest.raises(RuntimeError, match="see"):
        suite.run_job("species", job.path)

    assert not suite.output_dir("species", job.path).exists()
    assert not suite.lock_file("species", job.path).exists()
    assert not suite.lock_file("species", job.path).with_suffix(".running").exists()
    assert suite.log_file("species", job.path).is_file()
