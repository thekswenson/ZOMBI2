"""Wheel resources must work away from the source checkout, without Snakemake imports."""
from __future__ import annotations

import os
from pathlib import Path
import subprocess
import sys
import zipfile

import pytest


@pytest.mark.skipif(not os.environ.get("ZOMBI2_TEST_WHEEL"),
                    reason="set ZOMBI2_TEST_WHEEL to a built wheel for installed-package validation")
def test_installed_wheel_scaffolds_and_runs_native_pipeline(tmp_path):
    wheel = Path(os.environ["ZOMBI2_TEST_WHEEL"]).resolve()
    target = tmp_path / "installed"

    with zipfile.ZipFile(wheel) as archive:
        names = archive.namelist()
        assert "zombi2/snakemake/rules/zombi2.smk" in names
        assert "zombi2/snakemake/templates/Snakefile" in names
        assert "zombi2/snakemake/templates/config.toml" in names

        for level in ("species", "genomes", "sequences"):
            assert f"zombi2/snakemake/templates/Parameters/{level}.toml" in names

    subprocess.run([sys.executable, "-m", "pip", "install", "--no-deps", "--target", str(target),
                    str(wheel)], check=True, capture_output=True, text=True)
    env = dict(os.environ, PYTHONPATH=str(target))
    program = '''
import sys
from pathlib import Path
from zombi2.cli.main import main
from zombi2.snakemake.parameters import Suite, ZOMBI2_EXPORT_SNAKEFILE
assert "snakemake" not in sys.modules
assert Path(ZOMBI2_EXPORT_SNAKEFILE).is_file()
assert main(["snakemake", "project"]) == 0
root = Path("project")
(root / "Parameters/species.toml").write_text("birth=1.0\\nn-extant=3\\n")
(root / "Parameters/genomes.toml").write_text("initial-families=2\\nduplication=0.0\\ntransfer=0.0\\nloss=0.0\\norigination=0.0\\n")
(root / "Parameters/sequences.toml").write_text('model="jc69"\\nlength=12\\n')
suite = Suite(root)

for level in ("species", "genomes", "sequences"):
    job = suite.jobs(level)[0]
    suite.write_parameters(level, job.path)
    suite.run_job(level, job.path)

final = suite.output_dir("sequences", suite.jobs("sequences")[0].path)
assert list((final / "sequences/alignments").glob("*.fasta"))
assert str(final) in (final / "run.zombi2").read_text()
assert "snakemake" not in sys.modules
'''
    result = subprocess.run([sys.executable, "-c", program], cwd=tmp_path, env=env,
                            capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stdout + result.stderr
