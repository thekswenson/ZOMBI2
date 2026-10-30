"""Prepare an editable Snakemake suite without importing Snakemake itself."""
from __future__ import annotations

from pathlib import Path

_TEMPLATES = Path(__file__).parent / "templates"
_FILES = ("Snakefile", "config.toml", "Parameters/species.toml", "config.yaml",
          "Parameters/genomes.toml", "Parameters/sequences.toml")


def setup_suite(directory: str | Path) -> Path:
    """Copy the suite templates into ``directory``, refusing existing destinations.

    An existing project directory is allowed, but none of its files are replaced.
    Check every destination before writing, so a conflict leaves the project alone.
    Snakemake is needed to run the resulting workflow, not to prepare it.
    """
    project = Path(directory)

    if project.exists() and not project.is_dir():
        raise ValueError(f"not a directory: {project}")

    parameters = project / "Parameters"

    if parameters.is_symlink() or (parameters.exists() and not parameters.is_dir()):
        raise ValueError(f"expected a regular Parameters directory: {parameters}")

    conflicts = [project / name for name in _FILES
                 if (project / name).exists() or (project / name).is_symlink()]

    if conflicts:
        raise FileExistsError("refusing to overwrite: " + ", ".join(map(str, conflicts)))

    templates = {name: (_TEMPLATES / name).read_bytes() for name in _FILES}
    parameters.mkdir(parents=True, exist_ok=True)

    for name, content in templates.items():
        with (project / name).open("xb") as handle:
            handle.write(content)

    return project
