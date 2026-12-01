"""Reusable code for the HaloTag-MOR DMS reanalysis.

The notebooks share their project-root discovery, cohort definition, chemistry
helpers, statistical helpers and manifest handling through this package instead
of repeating them. Notebooks add ``<root>/src`` to ``sys.path`` and then import
from here, so no installation step is required.

Submodules
----------
``paths``
    Project-root discovery and canonical directory locations.
``data``
    Raw-table loaders, validation, and the authors' analysis cohort.
``chem``
    SMILES handling, fingerprints, descriptors and similarity matrices.
``stats``
    Reliability, multiple-testing, partial correlation and power helpers.
``manifest``
    Input checksums and cross-notebook run verification.
"""

from __future__ import annotations

from . import chem, data, manifest, paths, stats
from .data import (
    COHORT_FIRST_POSITION,
    COHORT_LAST_POSITION,
    COHORT_POSITION_COUNT,
    COHORT_SIZE,
    LIGAND_COUNT,
    author_cohort,
    effect_columns,
    effect_matrix,
    lfsr_columns,
    ligand_names,
    load_ligand_summary,
    load_position_summary,
    load_smiles,
    load_variant_scores,
    position_profiles,
    raw_file_paths,
    se_columns,
)
from .paths import find_project_root, raw_data_dir, results_dir

__all__ = [
    "COHORT_FIRST_POSITION",
    "COHORT_LAST_POSITION",
    "COHORT_POSITION_COUNT",
    "COHORT_SIZE",
    "LIGAND_COUNT",
    "author_cohort",
    "chem",
    "data",
    "effect_columns",
    "effect_matrix",
    "find_project_root",
    "lfsr_columns",
    "ligand_names",
    "load_ligand_summary",
    "load_position_summary",
    "load_smiles",
    "load_variant_scores",
    "manifest",
    "paths",
    "position_profiles",
    "raw_data_dir",
    "raw_file_paths",
    "results_dir",
    "se_columns",
    "stats",
]
