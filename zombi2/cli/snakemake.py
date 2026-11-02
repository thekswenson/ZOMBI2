"""``zombi2 snakemake`` — prepare an editable suite of simulation datasets."""
from __future__ import annotations

import argparse
import shlex

from zombi2.snakemake.scaffold import setup_suite


def _add_snakemake_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("directory", metavar="DIR", help="project directory to prepare")


def run(args, parser: argparse.ArgumentParser) -> int:
    """Prepare a suite; the optional Snakemake dependency is needed only to run it."""
    try:
        project = setup_suite(args.directory)
    except (OSError, ValueError) as e:
        parser.error(str(e))

    print(f"Prepared {project}/ with Snakefile, config.toml and parameters/*.toml.\n"
          f"Edit {project}/config.toml, then run:\n"
          f"  cd {shlex.quote(str(project))}\n"
          f"  snakemake -c 1\n"
          f"(ensure you environment has Snakemake installed)")
    return 0
