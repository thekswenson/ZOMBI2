"""Reusable Species → Genomes → Sequences suites using the native zombi2 CLI.

Only completion flags are tracked outputs. Datasets and successful-run locks
survive Snakemake's cleanup of outputs before a forced or failed job.
Set config['zombi2_config'] before including this file to select another suite.
"""
from pathlib import Path
from zombi2.snakemake.parameters import Suite, Level, ZOMBI2_COMPLETION_FLAG

configfile: "config.yaml"

_zombi2_config = Path(config.get("zombi2_config", "config.toml")).resolve()
ZOMBI2_SUITE = Suite(_zombi2_config.parent, _zombi2_config)
ZOMBI2_SIMDIR = str(ZOMBI2_SUITE.simdir)
ZOMBI2_STATE_DIR = str(ZOMBI2_SUITE.state_dir)

for _level in Level:
    for _kind, _method in (("DIRS", ZOMBI2_SUITE.parameter_dirs),
                           ("STRINGS", ZOMBI2_SUITE.parameter_strings)):
        globals()[f"ZOMBI2_{_level.upper()}_{_kind}"] = _method(_level)
        globals()[f"ZOMBI2_{_level.upper()}_{_kind}_WILDCARD"] = _method(_level, expanded=False)


def build_all_zombi2_targets(wildcards=None, level: Level = Level.SEQUENCES):
    """Use as a rule input callback, or call with level='species'/'genomes'."""
    return ZOMBI2_SUITE.targets(level)


rule zombi2_parameters_species:
    """Merge the project species default params and grid, with an effective seed."""
    input:
        defaults=str(ZOMBI2_SUITE.default_toml[Level.SPECIES])
    output:
        ZOMBI2_STATE_DIR + "/parameters/species/{zombi2_species}.toml"
    wildcard_constraints:
        zombi2_species=".+"
    params:
        effective=lambda w: ZOMBI2_SUITE.job(Level.SPECIES, w.zombi2_species).parameters
    run:
        ZOMBI2_SUITE.write_parameters(Level.SPECIES, wildcards.zombi2_species, output[0])


rule zombi2_parameters_genomes:
    """Merge the project genomes default params and grid, with an effective seed."""
    input:
        defaults=str(ZOMBI2_SUITE.default_toml[Level.GENOMES])
    output:
        ZOMBI2_STATE_DIR + "/parameters/genomes/{zombi2_genomes}.toml"
    wildcard_constraints:
        zombi2_genomes=".+"
    params:
        effective=lambda w: ZOMBI2_SUITE.job(Level.GENOMES, w.zombi2_genomes).parameters
    run:
        ZOMBI2_SUITE.write_parameters(Level.GENOMES, wildcards.zombi2_genomes, output[0])


rule zombi2_parameters_sequences:
    """Merge the project sequences default params and grid, with an effective seed."""
    input:
        defaults=str(ZOMBI2_SUITE.default_toml[Level.SEQUENCES])
    output:
        ZOMBI2_STATE_DIR + "/parameters/sequences/{zombi2_sequences}.toml"
    wildcard_constraints:
        zombi2_sequences=".+"
    params:
        effective=lambda w: ZOMBI2_SUITE.job(Level.SEQUENCES, w.zombi2_sequences).parameters
    run:
        ZOMBI2_SUITE.write_parameters(Level.SEQUENCES, wildcards.zombi2_sequences, output[0])


rule zombi2_run_species:
    """Publish one dated species-tree run, protected against replacement."""
    input:
        params=lambda w: str(ZOMBI2_SUITE.parameter_file(Level.SPECIES, w.zombi2_species))
    output:
        ZOMBI2_SIMDIR + "/species/{zombi2_species}/run/" + ZOMBI2_COMPLETION_FLAG
    wildcard_constraints:
        zombi2_species=".+"
    log:
        ZOMBI2_STATE_DIR + "/logs/species/{zombi2_species}.log"
    run:
        ZOMBI2_SUITE.run_job(Level.SPECIES, wildcards.zombi2_species)


rule zombi2_run_genomes:
    """Copy reusable species state and publish a self-contained genomes run."""
    input:
        params=lambda w: str(ZOMBI2_SUITE.parameter_file(Level.GENOMES, w.zombi2_genomes)),
        species=lambda w: ZOMBI2_SUITE.upstream_target(Level.GENOMES, w.zombi2_genomes)
    output:
        ZOMBI2_SIMDIR + "/genomes/{zombi2_genomes}/run/" + ZOMBI2_COMPLETION_FLAG
    wildcard_constraints:
        zombi2_genomes=".+"
    log:
        ZOMBI2_STATE_DIR + "/logs/genomes/{zombi2_genomes}.log"
    run:
        ZOMBI2_SUITE.run_job(Level.GENOMES, wildcards.zombi2_genomes)


rule zombi2_run_sequences:
    """Copy species/genomes state and publish a complete native sequence run."""
    input:
        params=lambda w: str(ZOMBI2_SUITE.parameter_file(Level.SEQUENCES, w.zombi2_sequences)),
        genomes=lambda w: ZOMBI2_SUITE.upstream_target(Level.SEQUENCES, w.zombi2_sequences)
    output:
        ZOMBI2_SIMDIR + "/sequences/{zombi2_sequences}/run/" + ZOMBI2_COMPLETION_FLAG
    wildcard_constraints:
        zombi2_sequences=".+"
    log:
        ZOMBI2_STATE_DIR + "/logs/sequences/{zombi2_sequences}.log"
    run:
        ZOMBI2_SUITE.run_job(Level.SEQUENCES, wildcards.zombi2_sequences)
