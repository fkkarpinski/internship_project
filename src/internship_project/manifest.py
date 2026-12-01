"""Input checksums and run manifests.

Notebook 01 writes files that notebooks 02, 03 and 04 read. Recording a hash of
every input and every exported table lets the later notebooks verify that they
are reading the output of the same run, instead of silently mixing results from
two different versions of the data.
"""

from __future__ import annotations

import hashlib
import json
import platform
from collections.abc import Sequence
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

__all__ = [
    "PACKAGES",
    "build_manifest",
    "environment_record",
    "hash_outputs",
    "sha256_file",
    "unexpected_files",
    "verify_manifest",
    "write_manifest",
]

PACKAGES = ["numpy", "pandas", "scipy", "matplotlib", "seaborn", "rdkit"]


def sha256_file(path: Path) -> str:
    """Return the SHA-256 hex digest of a file, read in chunks."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def environment_record() -> dict[str, object]:
    """Return the Python and package versions this run used."""
    packages = {}
    for package in PACKAGES:
        try:
            packages[package] = version(package)
        except PackageNotFoundError:
            packages[package] = "not installed"
    return {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "packages": packages,
    }


def hash_outputs(directory: Path, names: Sequence[str]) -> dict[str, str]:
    """Return ``{name: sha256}`` for exactly the files a notebook declares it wrote.

    Pass the names explicitly rather than globbing the directory. A results
    directory can also hold stale files from an earlier version of the notebook,
    and a manifest that hashed those would claim they came from this run - the
    opposite of what the manifest is for. Missing files raise.
    """
    directory = Path(directory)
    missing = [name for name in names if not (directory / name).is_file()]
    if missing:
        raise FileNotFoundError(
            f"Declared outputs are missing from {directory}: {missing}"
        )
    return {name: sha256_file(directory / name) for name in sorted(names)}


def unexpected_files(
    directory: Path, names: Sequence[str], patterns: tuple[str, ...] = ("*.csv", "*.json")
) -> list[str]:
    """Return files in ``directory`` that this run did not write.

    These are almost always leftovers from an earlier version of the notebook.
    They are reported rather than deleted, because deciding what to do with a
    previous run's output is not this function's call.
    """
    directory = Path(directory)
    present: set[str] = set()
    for pattern in patterns:
        present.update(path.name for path in directory.glob(pattern))
    return sorted(present - set(names) - {"manifest.json"})


def build_manifest(
    inputs: dict[str, Path],
    project_root: Path,
    outputs: dict[str, str] | None = None,
    **extra: object,
) -> dict[str, object]:
    """Assemble a manifest of input hashes, output hashes and the environment."""
    return {
        "inputs": {
            name: {
                "path": str(Path(path).resolve().relative_to(project_root)),
                "sha256": sha256_file(path),
            }
            for name, path in inputs.items()
        },
        "outputs": outputs or {},
        "environment": environment_record(),
        **extra,
    }


def write_manifest(path: Path, manifest: dict[str, object]) -> None:
    """Write a manifest as indented JSON with a trailing newline."""
    Path(path).write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False, default=str) + "\n",
        encoding="utf-8",
    )


def verify_manifest(
    manifest_path: Path, files: dict[str, Path], strict: bool = True
) -> dict[str, str]:
    """Check that ``files`` match the hashes recorded in an upstream manifest.

    ``files`` maps the name used in the manifest's ``outputs`` block to the local
    path being read. Returns a per-file status. With ``strict=True`` any mismatch
    raises, so a notebook cannot quietly combine tables from two different runs.
    """
    manifest_path = Path(manifest_path)
    if not manifest_path.is_file():
        message = (
            f"No upstream manifest at {manifest_path}. "
            "Run the notebook that produces it before this one."
        )
        if strict:
            raise FileNotFoundError(message)
        return {name: "manifest missing" for name in files}

    recorded = json.loads(manifest_path.read_text(encoding="utf-8")).get("outputs", {})
    status: dict[str, str] = {}
    problems: list[str] = []
    for name, path in files.items():
        path = Path(path)
        if not path.is_file():
            status[name] = "file missing"
            problems.append(f"{name}: file missing at {path}")
        elif name not in recorded:
            status[name] = "not in manifest"
            problems.append(f"{name}: not recorded in {manifest_path.name}")
        elif recorded[name] != sha256_file(path):
            status[name] = "hash mismatch"
            problems.append(f"{name}: hash differs from the recorded run")
        else:
            status[name] = "verified"
    if problems and strict:
        raise ValueError(
            "Upstream outputs do not match the recorded run:\n  "
            + "\n  ".join(problems)
            + "\nRe-run the upstream notebook to regenerate them."
        )
    return status
