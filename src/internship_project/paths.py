"""Project-root discovery and canonical directory locations.

Every notebook and test locates the repository the same way: walk upwards from
the current working directory until a ``pyproject.toml`` sits next to a
``data/raw`` directory. This keeps the notebooks runnable from ``notebooks/``,
from the repository root, or from an editor with any working directory.
"""

from __future__ import annotations

from pathlib import Path

__all__ = ["find_project_root", "raw_data_dir", "results_dir"]


def find_project_root(start: Path | str | None = None) -> Path:
    """Return the repository root.

    Parameters
    ----------
    start
        Directory to start searching from. Defaults to the current working
        directory.

    Raises
    ------
    FileNotFoundError
        If no ancestor directory holds both ``pyproject.toml`` and ``data/raw``.
    """
    origin = Path(start).resolve() if start is not None else Path.cwd().resolve()
    for candidate in (origin, *origin.parents):
        if (candidate / "pyproject.toml").is_file() and (candidate / "data/raw").is_dir():
            return candidate
    raise FileNotFoundError(
        "Cannot locate the project root: no ancestor of "
        f"{origin} contains both pyproject.toml and data/raw. "
        "See README.md for the expected input files."
    )


def raw_data_dir(root: Path | None = None) -> Path:
    """Return ``data/raw`` for the given (or discovered) project root."""
    return (root if root is not None else find_project_root()) / "data/raw"


def results_dir(name: str, root: Path | None = None, create: bool = True) -> Path:
    """Return ``results/<name>``, creating it by default."""
    path = (root if root is not None else find_project_root()) / "results" / name
    if create:
        path.mkdir(parents=True, exist_ok=True)
    return path
