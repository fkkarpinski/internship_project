"""Loading and validation of the raw DMS tables, and the analysis cohort.

The cohort definition (complete missense variants at positions 65-355) is
repeated in every notebook in the project, so it lives here once. Every loader
validates its table and raises rather than returning something subtly wrong.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .paths import raw_data_dir

__all__ = [
    "COHORT_FIRST_POSITION",
    "COHORT_LAST_POSITION",
    "COHORT_POSITION_COUNT",
    "COHORT_SIZE",
    "LIGAND_COUNT",
    "RAW_FILES",
    "author_cohort",
    "effect_columns",
    "effect_matrix",
    "lfsr_columns",
    "ligand_names",
    "load_ligand_summary",
    "load_position_summary",
    "load_smiles",
    "load_variant_scores",
    "position_profiles",
    "raw_file_paths",
    "se_columns",
]

LIGAND_COUNT = 15
COHORT_FIRST_POSITION = 65
COHORT_LAST_POSITION = 355
COHORT_SIZE = 5519
COHORT_POSITION_COUNT = 291

RAW_FILES = {
    "variants": "01_variant_scores.csv",
    "dose_response": "02_dose_response_scores.csv",
    "positions": "03_position_summary.csv",
    "position_lof_gof": "04_position_lof_gof.csv",
    "ligands": "05_ligand_summary.csv",
    "smiles": "raw_smiles.tsv",
}


def raw_file_paths(root: Path | None = None, keys: list[str] | None = None) -> dict[str, Path]:
    """Return ``{key: path}`` for the raw input files, checking that they exist."""
    directory = raw_data_dir(root)
    selected = RAW_FILES if keys is None else {k: RAW_FILES[k] for k in keys}
    paths = {key: directory / filename for key, filename in selected.items()}
    missing = sorted(key for key, path in paths.items() if not path.is_file())
    if missing:
        raise FileNotFoundError(
            f"Missing raw input files: {[RAW_FILES[key] for key in missing]}. "
            f"Expected them in {directory}; see README.md."
        )
    return paths


def effect_columns(ligands: list[str]) -> list[str]:
    """Return the per-ligand effect column names."""
    return [f"{ligand}_effect" for ligand in ligands]


def se_columns(ligands: list[str]) -> list[str]:
    """Return the per-ligand standard-error column names."""
    return [f"{ligand}_effect_se" for ligand in ligands]


def lfsr_columns(ligands: list[str]) -> list[str]:
    """Return the per-ligand local-false-sign-rate column names."""
    return [f"{ligand}_lfsr" for ligand in ligands]


def load_ligand_summary(root: Path | None = None) -> pd.DataFrame:
    """Load ``05_ligand_summary.csv`` indexed by ligand, validating the index."""
    path = raw_file_paths(root, ["ligands"])["ligands"]
    table = pd.read_csv(path)
    if table["ligand"].isna().any() or table["ligand"].duplicated().any():
        raise ValueError("Ligand names must be present and unique.")
    if len(table) != LIGAND_COUNT:
        raise ValueError(f"Expected {LIGAND_COUNT} ligands, found {len(table)}.")
    return table.set_index("ligand")


def ligand_names(ligand_summary: pd.DataFrame) -> list[str]:
    """Return the ligand names in the order given by the summary table."""
    return ligand_summary.index.tolist()


def load_variant_scores(root: Path | None = None) -> pd.DataFrame:
    """Load ``01_variant_scores.csv``, validating the HGVS identifiers."""
    path = raw_file_paths(root, ["variants"])["variants"]
    table = pd.read_csv(path, low_memory=False)
    if table["hgvs"].isna().any() or table["hgvs"].duplicated().any():
        raise ValueError("Variant HGVS identifiers must be present and unique.")
    return table


def load_position_summary(root: Path | None = None) -> pd.DataFrame:
    """Load ``03_position_summary.csv`` indexed by receptor position."""
    path = raw_file_paths(root, ["positions"])["positions"]
    return pd.read_csv(path).set_index("position")


def load_smiles(root: Path | None = None, ligands: list[str] | None = None) -> pd.DataFrame:
    """Load ``raw_smiles.tsv``, validating names against the ligand panel.

    Passing ``ligands`` turns a name mismatch into an error here instead of a
    confusing ``KeyError`` or a silent frame-instead-of-scalar lookup later.
    """
    path = raw_file_paths(root, ["smiles"])["smiles"]
    table = pd.read_table(path)
    expected_columns = {"ligand", "smiles"}
    if not expected_columns.issubset(table.columns):
        raise ValueError(f"raw_smiles.tsv must have columns {sorted(expected_columns)}.")
    if table["ligand"].isna().any() or table["ligand"].duplicated().any():
        raise ValueError("SMILES table ligand names must be present and unique.")
    if table["smiles"].isna().any() or table["smiles"].str.strip().eq("").any():
        raise ValueError("Every ligand in raw_smiles.tsv must carry a SMILES string.")
    if ligands is not None:
        mismatch = set(table["ligand"]).symmetric_difference(ligands)
        if mismatch:
            raise ValueError(
                "raw_smiles.tsv ligand names do not match the ligand panel; "
                f"symmetric difference: {sorted(mismatch)}"
            )
        table = table.set_index("ligand").loc[ligands].reset_index()
    return table


def author_cohort(
    variants: pd.DataFrame, ligands: list[str], strict: bool = True
) -> pd.DataFrame:
    """Return the authors' PCA cohort: complete missense variants at 65-355.

    With ``strict=True`` the expected size (5,519 variants over 291 positions)
    is asserted, so a changed input file fails loudly instead of quietly
    shifting every downstream number.
    """
    effects = effect_columns(ligands)
    missing = [column for column in effects if column not in variants.columns]
    if missing:
        raise ValueError(f"Missing ligand effect columns: {missing}")
    region = variants["type"].eq("missense") & variants["position"].between(
        COHORT_FIRST_POSITION, COHORT_LAST_POSITION
    )
    cohort = variants.loc[region].dropna(subset=effects).copy()
    cohort["position"] = cohort["position"].astype(int)
    if not np.isfinite(cohort[effects].to_numpy()).all():
        raise ValueError("Non-finite ligand effects in the cohort.")
    if strict:
        if len(cohort) != COHORT_SIZE:
            raise ValueError(
                f"Expected {COHORT_SIZE} cohort variants, got {len(cohort)}."
            )
        positions = np.sort(cohort["position"].unique())
        expected = np.arange(COHORT_FIRST_POSITION, COHORT_LAST_POSITION + 1)
        if not np.array_equal(positions, expected):
            raise ValueError("Cohort positions are not the contiguous range 65-355.")
    return cohort


def effect_matrix(cohort: pd.DataFrame, ligands: list[str]) -> pd.DataFrame:
    """Return the variants x ligands effect matrix indexed by HGVS."""
    matrix = cohort.set_index("hgvs")[effect_columns(ligands)].copy()
    matrix.columns = ligands
    return matrix


def position_profiles(cohort: pd.DataFrame, ligands: list[str]) -> pd.DataFrame:
    """Return per-position mean missense effects, one column per ligand."""
    profiles = cohort.groupby("position")[effect_columns(ligands)].mean()
    profiles.columns = ligands
    return profiles
