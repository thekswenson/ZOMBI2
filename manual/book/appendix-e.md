# Snakemake simulation suites

<!-- --8<-- [start:snakemake] -->

When testing methods on simulated data, it is essential to test them over
varying parameters.  Our [Snakemake](https://snakemake.github.io/) framework
helps generate suites of test data.

A simulation suite generates datasets over a Cartesian product of parameter
values, with separate replicates for Species, Genomes and Sequences.  Tests of
varying parameters at one level do not change the simulations at a previous
level.  So, species simulations are shared by all matching Genomes runs, and
Genomes simulations by all matching Sequences runs.

There are two ways to use the framework:

1. Use the `zombi2 snakemake` command to generate a suite of test datasets in      
   your project directory.

2. Import our library in your Snakefile.


### Prepare and run a suite with `zombi2 snakemake`

Create and run a test suite directory with the following commands:

```bash
pip install 'zombi2[snakemake]'
zombi2 snakemake my_suite
cd my_suite
# Edit config.toml before running:
snakemake -c 1
```

The setup command creates `Snakefile`, `config.toml`, and three baseline files:
`parameters/species.toml`, `parameters/genomes.toml`, and `parameters/sequences.toml`.
Each of these TOML files are an ordinary zombi2 `--params` TOML file.
The files in the `parameters/` directory define the defaults for **this project**.
The defaults should specify a single value per parameter.

The `config.toml` file specifies those parameters that should be varied.  Each
parameter in this file should have mutiple values appearing as a list.  Each 
Variable parameter...


its comments explain conditional defaults and model-specific options. For example, replace the
Species `n-extant` stop condition with `total-time` rather than enabling both.

When any alternative of a grid parameter differs from its
baseline, that parameter appears in directory names for **all** its alternatives, including the
baseline value.
Run `snakemake -n` to inspect the jobs before starting them; `-c` sets the number of available cores.

### Baselines and grids

In `config.toml`, a scalar fixes one parameter and a list enumerates alternatives. Each parameter's
alternatives are combined with every alternative of the others. The following configuration produces
two Species replicates, each with two Genomes replicates, and two lengths per Genomes run:

```toml
[suite]
simdir = "simulations"
species_reps = 2
genomes_reps = 2
sequences_reps = 1

[species]
n-extant = 10

[genomes]
loss = [0.1, 0.25]

[sequences]
length = [500, 1000]
```

That gives 2 Species runs, 8 Genomes runs and 16 Sequences runs. Baseline arrays, by contrast, are
single parameter values. For example, these lines in `parameters/sequences.toml` fix the model and
its four nucleotide frequencies:

```toml
model = "gtr"
frequencies = [0.3, 0.2, 0.2, 0.3]
```

To sweep whole frequency arrays, use nested arrays in `config.toml`:

```toml
[sequences]
model = "gtr"
length = [500, 1000]
frequencies = [
    [0.25, 0.25, 0.25, 0.25],
    [0.30, 0.20, 0.20, 0.30],
]
```

This creates four combinations: two lengths times two frequency arrays. A flat array in the grid
would instead enumerate scalar values, which is not valid for `frequencies`. For a fixed array in
the grid, wrap it once: `frequencies = [[0.3, 0.2, 0.2, 0.3]]`.

Ordinary zombi2 rate expressions remain strings, for example
`loss = ["PerCopy(0.1)", "PerCopy(0.2).changing_at({0: 1.0, 3: 2.0})"]`.
Keep model-specific settings consistent when sweeping models or resolutions. Do not remove the
outputs needed by later stages; the baseline templates retain all applicable default outputs.

### Replicates, paths and protection

Replicate numbers start at zero. Without an explicit `seed`, the workflow derives a deterministic
seed per simulation and replicate, recording it in the generated parameters and normal run logs.
Adding a Sequences combination does not change the Species or Genomes simulation it reuses.
An explicit seed in a baseline or grid is honored unchanged, so replicates with that seed can be
identical intentionally.

Each stage lives beneath `simulations/species/`, `simulations/genomes/`, or
`simulations/sequences/`. Parameter paths accumulate hierarchically: Species parameters and
replicate, then Genomes parameters and replicate, then Sequences parameters and replicate.
A grid parameter contributes a path component when at least one of its alternatives differs from
its project baseline; every alternative then includes that component. For example, with baseline
`duplication = 0.2`, the grid `duplication = [0.1, 0.2]` produces both `duplication-0.1` and
`duplication-0.2`. A parameter set only to its baseline value is omitted. Complex values are encoded
safely in path names. Parameters appear in alphabetical order, independent
of the order of keys in the grid. For example, a baseline-only final run is at
`simulations/sequences/speciesparams-rep0/genomesparams-rep0/sequencesparams-rep0/run/`.
Levels without parameter components add only their replicate directory, with no placeholder directory.
The terminal `run/` keeps baseline and non-baseline combinations from overlapping. Each completed
Sequences run has `species/`, `genomes/`, `sequences/`, and the usual `run.zombi2` report. Its
inherited `species/` and `genomes/` directories are relative symbolic links to the upstream runs;
keep those upstream runs alongside it, or move the whole simulation tree together, so the links
continue to resolve. Effective per-level TOML files are copied into its `.suite/` directory.
Workflow parameters, execution logs, and locks live under a simulation-root-specific subdirectory
of the project's `.zombi2/` directory; keep that workflow state when resuming a suite.

Completed simulations are protected by per-job lock files. A second unchanged invocation does
nothing. Forcing execution or changing an input baseline does **not** silently replace a locked
simulation. The error identifies its lock and dataset directory; remove **both** only when
intentionally regenerating that simulation and account for all downstream datasets sharing it.
Completion markers are tracked rather than dataset directories, so Snakemake cannot delete the
dataset before the lock check. If a forced attempt removes a completion marker, its lock and data
remain protected. Prefer a new `simdir` when
changing a completed suite's baselines. Do not bypass protection with `--force` on the simulation
commands.

### Include the rules in another Snakefile

The include interface is independent of the setup command. Start with the same project TOML files,
then include the packaged library in your own Snakefile:

```snakemake
from zombi2.snakemake.parameters import ZOMBI2_EXPORT_SNAKEFILE

include: ZOMBI2_EXPORT_SNAKEFILE

rule all:
    input:
        build_all_zombi2_targets
    default_target: True
```

`ZOMBI2_SNAKEFILE` is the equivalent include used by the generated template.
`build_all_zombi2_targets` supplies the final configured simulation targets for another rule's
inputs. Keep your own aggregate rule explicitly marked `default_target: True` so an included
wildcard rule does not become the default target. To select another project's TOML config, set
`config["zombi2_config"] = "/path/to/project/config.toml"` before the include; its `parameters/`
and relative `simdir` are resolved beside that config.

The included rules expose these helpers:

| Name | Meaning |
|---|---|
| `ZOMBI2_SUITE` | Validated suite; `jobs(level)` returns jobs with typed effective parameters |
| `ZOMBI2_SIMDIR` | Absolute simulation root |
| `ZOMBI2_SPECIES_DIRS`, `ZOMBI2_GENOMES_DIRS`, `ZOMBI2_SEQUENCES_DIRS` | Relative parameter paths with expanded replicate numbers, without trailing slashes |
| Corresponding `_DIRS_WILDCARD` names | Parameter paths containing `{species_rep}`, `{genomes_rep}`, `{sequences_rep}` as applicable |
| Corresponding `_STRINGS` and `_STRINGS_WILDCARD` names | Single-component labels for the same parameter paths |
| `build_all_zombi2_targets` | Final completion markers; call with `level="species"` or `level="genomes"` for earlier stages |

For a downstream analysis, depend on completion markers and obtain the datasets from the suite:

```snakemake
rule analyze:
    input:
        build_all_zombi2_targets
    output:
        "analysis.done"
    params:
        runs=[str(ZOMBI2_SUITE.output_dir("sequences", p)) for p in ZOMBI2_SEQUENCES_DIRS]
    shell:
        "my_analysis {params.runs:q} && touch {output:q}"
```

where `my_analysis` is the program your testing. The marker dependency schedules the
simulations, while `params.runs` supplies their paths; arbitrary files inside a dataset are not
individual Snakemake outputs. Python helpers are also available without importing Snakemake:
`Suite(project).parameter_dirs(level, expanded=False)` and `parameter_strings` provide the wildcard
forms, and `Suite(project).targets(level)` provides the expanded completion markers.
The Python API uses `Level`, imported from `zombi2.snakemake.parameters`, for level arguments:
`Level.SPECIES`, `Level.GENOMES`, and `Level.SEQUENCES`. Iterate over `Level` in workflow order;
`Level(text)` converts and validates an external string. Each member's `predecessor` property
returns the preceding level (`None` for Species), and `chain` returns the ordered levels up to and
including that member. The members retain their lowercase string
values for configuration keys, paths, and CLI commands.

<!-- --8<-- [end:snakemake] -->
