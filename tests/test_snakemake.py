"""The editable suite interface, including the rules in an actual Snakemake process."""
from __future__ import annotations

import os
from pathlib import Path
import subprocess
import sys

import pytest

from zombi2.cli._params import load_params_file
from zombi2.cli.main import main
from zombi2.snakemake.scaffold import setup_suite

_ROOT = Path(__file__).resolve().parents[1]


def test_setup_and_command_help(tmp_path, capsys):
    project = tmp_path / "my suite"
    assert main(["snakemake", str(project)]) == 0
    output = capsys.readouterr().out
    assert "snakemake -c 1" in output
    assert f"cd '{project}'" in output
    assert (project / "Snakefile").is_file()
    assert (project / "config.toml").is_file()
    assert (project / "config.yaml").is_file()
    assert not (project / "Parameters").exists()
    assert sorted(p.name for p in (project / "parameters").iterdir()) == [
        "genomes.toml", "sequences.toml", "species.toml"]

    with pytest.raises(SystemExit) as exc:
        main(["tools", "-h"])

    assert exc.value.code == 0
    tools_help = capsys.readouterr().out
    assert "snakemake" not in tools_help
    assert "Analyses that read a finished run" in tools_help

    for argv in (["-h"], ["snakemake", "-h"]):
        with pytest.raises(SystemExit) as exc:
            main(argv)

        assert exc.value.code == 0
        assert "snakemake" in capsys.readouterr().out

    with pytest.raises(SystemExit) as exc:
        main(["tools", "snakemake", str(tmp_path / "invalid")])

    assert exc.value.code == 2
    assert not (tmp_path / "invalid").exists()


def test_baseline_templates_are_native_cli_params(tmp_path):
    import argparse

    from zombi2.cli import genomes, sequences, species

    project = setup_suite(tmp_path)

    for level, adder in [("species", species._add_species_args),
                         ("genomes", genomes._add_genomes_args),
                         ("sequences", sequences._add_sequence_args)]:
        parser = argparse.ArgumentParser()
        adder(parser)
        params = load_params_file(str(project / "parameters" / f"{level}.toml"),
                                  {a.dest for a in parser._actions}, level, {level})
        assert params
        assert "seed" not in params


def test_setup_refuses_existing_file_without_partial_writes(tmp_path, capsys):
    parameters = tmp_path / "parameters"
    parameters.mkdir()
    baseline = parameters / "genomes.toml"
    baseline.write_text("loss = 0.75\n")

    with pytest.raises(SystemExit) as exc:
        main(["snakemake", str(tmp_path)])

    assert exc.value.code == 2
    assert "refusing to overwrite" in capsys.readouterr().err
    assert baseline.read_text() == "loss = 0.75\n"
    assert not (tmp_path / "Snakefile").exists()
    assert not (parameters / "species.toml").exists()


def test_setup_allows_unrelated_files(tmp_path):
    note = tmp_path / "notes.txt"
    note.write_text("keep me")
    setup_suite(tmp_path)
    assert note.read_text() == "keep me"


@pytest.mark.parametrize("conflict", ["file", "parameters-file", "dangling-symlink"])
def test_setup_rejects_bad_destinations(tmp_path, conflict):
    if conflict == "file":
        project = tmp_path / "project"
        project.write_text("keep")
    else:
        project = tmp_path

        if conflict == "parameters-file":
            (project / "parameters").write_text("keep")
        else:
            (project / "Snakefile").symlink_to(project / "absent")

    with pytest.raises((ValueError, OSError)):
        setup_suite(project)

    assert not (tmp_path / "config.toml").exists()


def _snakemake(project, *args, success=True):
    pytest.importorskip("snakemake")
    env = dict(os.environ)
    env["PYTHONPATH"] = str(_ROOT) + os.pathsep + env.get("PYTHONPATH", "")
    result = subprocess.run([sys.executable, "-m", "snakemake", "--cores", "1", *args],
                            cwd=project, env=env, capture_output=True, text=True, timeout=180)

    if success:
        assert result.returncode == 0, result.stdout + result.stderr
    else:
        assert result.returncode != 0, result.stdout + result.stderr

    return result.stdout + result.stderr


def _small_suite(project):
    setup_suite(project)
    (project / "parameters/species.toml").write_text("birth = 1.0\nn-extant = 3\n")
    (project / "parameters/genomes.toml").write_text(
        'resolution = "family"\ninitial-families = 2\nduplication = 0.0\n'
        'transfer = 0.0\nloss = 0.0\norigination = 0.0\n')
    (project / "parameters/sequences.toml").write_text('model = "gtr"\nlength = 12\n')
    (project / "config.toml").write_text(
        '[suite]\nsimdir = "simulations"\nspecies_reps = 1\n'
        'genomes_reps = 2\nsequences_reps = 1\n'
        '[species]\n[genomes]\n[sequences]\nlength = [12, 16]\n'
        'frequencies = [[0.25, 0.25, 0.25, 0.25], [0.3, 0.2, 0.2, 0.3]]\n')


def test_real_suite_reuses_upstream_and_does_not_rerun(tmp_path):
    project = tmp_path / "suite with spaces"
    _small_suite(project)
    _snakemake(project, "--dry-run")
    _snakemake(project)
    simulations = project / "simulations"
    species_runs = list((simulations / "species").rglob("run.zombi2"))
    genome_runs = list((simulations / "genomes").rglob("run.zombi2"))
    sequence_runs = list((simulations / "sequences").rglob("run.zombi2"))
    assert len(species_runs) == 1
    assert len(genome_runs) == 2
    assert len(sequence_runs) == 8

    for report in sequence_runs:
        run = report.parent
        assert (run / "species/species_complete.nwk").is_file()
        assert (run / "genomes/genome_events.tsv").is_file()
        assert list((run / "sequences/alignments").glob("*.fasta"))
        assert "TO REPRODUCE" in report.read_text()
        assert str(run) in report.read_text()

    config = project / "config.toml"
    original_config = config.read_text()
    config.write_text(original_config.replace("length = [12, 16]", "length = [12, 16, 20]"))
    added = _snakemake(project, "--dry-run")
    import re

    assert not re.search(r"^zombi2_run_(species|genomes)\s+\d", added, re.MULTILINE)
    assert re.search(r"^zombi2_run_sequences\s+4", added, re.MULTILINE)
    config.write_text(original_config)
    before = {p: p.read_bytes() for report in [*species_runs, *genome_runs, *sequence_runs]
              for p in report.parent.rglob("*") if p.is_file()}
    output = _snakemake(project)
    assert "Nothing to be done" in output
    output = _snakemake(project, "--forceall", success=False)
    assert "lock" in output.lower()

    for path, content in before.items():
        # Snakemake may remove a tracked completion marker on a forced execution;
        # the simulation files and lock must remain intact.
        if path.exists():
            assert path.read_bytes() == content

    for report in [*species_runs, *genome_runs, *sequence_runs]:
        assert report.exists()

    baseline = project / "parameters/species.toml"
    baseline.write_text(baseline.read_text().replace("birth = 1.0", "birth = 2.0"))
    output = _snakemake(project, success=False)
    assert "lock" in output.lower()

    for report in [*species_runs, *genome_runs, *sequence_runs]:
        assert report.exists()


def test_external_snakefile_can_include_rules(tmp_path):
    _small_suite(tmp_path)
    (tmp_path / "Snakefile").write_text(
        'from zombi2.snakemake.parameters import ZOMBI2_EXPORT_SNAKEFILE\n'
        'include: ZOMBI2_EXPORT_SNAKEFILE\n\n'
        'rule downstream:\n'
        '    input: build_all_zombi2_targets\n'
        '    output: "analysis.done"\n'
        '    default_target: True\n'
        '    shell: "touch {output:q}"\n')
    _snakemake(tmp_path, "--dry-run")
