"""Ligand chemistry: SMILES handling, fingerprints, descriptors, similarity.

The fingerprint and SMILES options are deliberately parameterised, because the
specification grid in notebook 02 varies them: Morgan radius, feature-based
(FCFP) invariants, MACCS keys, the RDKit path fingerprint, chirality, and
desalting/neutralisation of the input SMILES.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

__all__ = [
    "DESCRIPTOR_COLUMNS",
    "FINGERPRINT_SPECS",
    "descriptor_distance_matrix",
    "descriptor_table",
    "fingerprint_matrix",
    "inchikey",
    "mol_from_smiles",
    "rdkit_descriptors",
    "sanitize_smiles",
    "scaffold_identity_matrix",
    "tanimoto_matrix",
]

RDLogger.DisableLog("rdApp.info")

DESCRIPTOR_COLUMNS = [
    "MolWt",
    "LogP",
    "TPSA",
    "HBD",
    "HBA",
    "RotBonds",
    "RingCount",
    "FractionCSP3",
    "Ro5_violations",
]


def sanitize_smiles(
    smiles: str, desalt: bool = False, uncharge: bool = False
) -> str | None:
    """Return a canonical SMILES string, or ``None`` if parsing fails.

    ``desalt`` keeps only the largest covalent fragment and ``uncharge``
    neutralises formal charges. Both are off by default, matching the raw input.
    """
    if not isinstance(smiles, str):
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        if desalt:
            mol = rdMolStandardize.LargestFragmentChooser().choose(mol)
        if uncharge:
            mol = rdMolStandardize.Uncharger().uncharge(mol)
        Chem.SanitizeMol(mol)
        return Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    except Exception:
        return None


def mol_from_smiles(smiles: str | None) -> Chem.Mol:
    """Parse a SMILES string, raising on failure instead of returning ``None``."""
    if not isinstance(smiles, str):
        raise ValueError(f"Expected a SMILES string, got {type(smiles).__name__}.")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit could not parse the SMILES string {smiles!r}.")
    return mol


def inchikey(mol: Chem.Mol) -> str:
    """Return the standard InChIKey, used to verify identity and stereochemistry."""
    key = Chem.MolToInchiKey(mol)
    if not key:
        raise ValueError("RDKit could not generate an InChIKey for this molecule.")
    return key


def _morgan(radius: int, chirality: bool, features: bool) -> Callable[[Chem.Mol], np.ndarray]:
    invariants = (
        rdFingerprintGenerator.GetMorganFeatureAtomInvGen() if features else None
    )
    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=radius,
        fpSize=2048,
        includeChirality=chirality,
        atomInvariantsGenerator=invariants,
    )
    return lambda mol: generator.GetFingerprintAsNumPy(mol)


def _rdkit_path() -> Callable[[Chem.Mol], np.ndarray]:
    generator = rdFingerprintGenerator.GetRDKitFPGenerator(fpSize=2048)
    return lambda mol: generator.GetFingerprintAsNumPy(mol)


def _maccs() -> Callable[[Chem.Mol], np.ndarray]:
    return lambda mol: np.frombuffer(
        rdMolDescriptors.GetMACCSKeysFingerprint(mol).ToBitString().encode(), "u1"
    ) - ord("0")


#: Named fingerprint builders used by the notebook 02 specification grid.
FINGERPRINT_SPECS: dict[str, Callable[[], Callable[[Chem.Mol], np.ndarray]]] = {
    "morgan_r2": lambda: _morgan(2, chirality=False, features=False),
    "morgan_r3": lambda: _morgan(3, chirality=False, features=False),
    "morgan_r2_chiral": lambda: _morgan(2, chirality=True, features=False),
    "morgan_r3_chiral": lambda: _morgan(3, chirality=True, features=False),
    "fcfp_r2": lambda: _morgan(2, chirality=False, features=True),
    "maccs": _maccs,
    "rdkit_path": _rdkit_path,
}


def fingerprint_matrix(
    mols: Sequence[Chem.Mol], builder: Callable[[Chem.Mol], np.ndarray]
) -> np.ndarray:
    """Stack binary fingerprints into an ``(n_molecules, n_bits)`` integer matrix."""
    rows = [np.asarray(builder(mol), dtype=np.int64) for mol in mols]
    widths = {row.shape for row in rows}
    if len(widths) != 1:
        raise ValueError(f"Fingerprints have inconsistent widths: {widths}")
    return np.stack(rows)


def tanimoto_matrix(
    mols: Sequence[Chem.Mol],
    labels: Sequence[str],
    builder: Callable[[Chem.Mol], np.ndarray],
) -> pd.DataFrame:
    """Return the symmetric Tanimoto similarity matrix for ``mols``."""
    if len(mols) != len(labels):
        raise ValueError("mols and labels must have the same length.")
    bits = fingerprint_matrix(mols, builder)
    intersections = bits @ bits.T
    counts = bits.sum(axis=1)
    unions = counts[:, None] + counts[None, :] - intersections
    similarities = np.divide(
        intersections,
        unions,
        out=np.ones_like(intersections, dtype=float),
        where=unions != 0,
    )
    matrix = pd.DataFrame(similarities, index=list(labels), columns=list(labels))
    if not np.allclose(matrix.to_numpy(), matrix.to_numpy().T):
        raise ValueError("Tanimoto matrix is not symmetric.")
    if not np.allclose(np.diag(matrix.to_numpy()), 1.0):
        raise ValueError("Tanimoto matrix diagonal is not 1.")
    return matrix


def rdkit_descriptors(mol: Chem.Mol) -> dict[str, float]:
    """Return the nine physicochemical descriptors used throughout the project."""
    molecular_weight = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    donors = Lipinski.NumHDonors(mol)
    acceptors = Lipinski.NumHAcceptors(mol)
    return {
        "MolWt": molecular_weight,
        "LogP": logp,
        "TPSA": rdMolDescriptors.CalcTPSA(mol),
        "HBD": donors,
        "HBA": acceptors,
        "RotBonds": Lipinski.NumRotatableBonds(mol),
        "RingCount": Lipinski.RingCount(mol),
        "FractionCSP3": Lipinski.FractionCSP3(mol),
        "Ro5_violations": sum(
            [molecular_weight > 500, logp > 5, donors > 5, acceptors > 10]
        ),
    }


def descriptor_table(mols: Sequence[Chem.Mol], labels: Sequence[str]) -> pd.DataFrame:
    """Return a ligands x descriptors table."""
    return pd.DataFrame(
        [rdkit_descriptors(mol) for mol in mols], index=list(labels)
    ).reindex(columns=DESCRIPTOR_COLUMNS)


def descriptor_distance_matrix(descriptors: pd.DataFrame) -> pd.DataFrame:
    """Euclidean distance on z-scored descriptors.

    This is the independent chemical measure that makes the descriptor section
    of notebook 02 load-bearing rather than decorative: it enters the
    specification grid as an alternative to fingerprint similarity.
    """
    values = descriptors.astype(float).replace([np.inf, -np.inf], np.nan)
    if values.isna().to_numpy().any():
        raise ValueError("Descriptor table contains missing or non-finite values.")
    scaled = (values - values.mean()) / values.std(ddof=0).replace(0, 1)
    difference = scaled.to_numpy()[:, None, :] - scaled.to_numpy()[None, :, :]
    distances = np.sqrt((difference**2).sum(axis=2))
    return pd.DataFrame(distances, index=descriptors.index, columns=descriptors.index)


def scaffold_identity_matrix(
    chemotypes: pd.Series, labels: Sequence[str]
) -> pd.DataFrame:
    """Binary 'same chemotype' indicator, as a coarse alternative to Tanimoto.

    If the Tanimoto matrix behaves as a shared-scaffold flag rather than a
    continuous measure, the claim under test is about scaffold class, not
    graded chemical similarity. This matrix makes that alternative explicit.
    """
    values = chemotypes.reindex(list(labels))
    if values.isna().any():
        raise ValueError("Every ligand needs a chemotype for the indicator matrix.")
    same = values.to_numpy()[:, None] == values.to_numpy()[None, :]
    return pd.DataFrame(same.astype(float), index=list(labels), columns=list(labels))
