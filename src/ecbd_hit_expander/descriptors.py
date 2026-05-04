"""Lipinski / basic physchem descriptors for hits and analogues.

Returns a flat dict so callers can pd.DataFrame.from_records() easily.
"""

from __future__ import annotations

from rdkit.Chem import Descriptors, Lipinski, Mol

from .standardise import parse_smiles

DESCRIPTOR_KEYS: tuple[str, ...] = (
    "MolWt",
    "LogP",
    "NumHDonors",
    "NumHAcceptors",
    "TPSA",
    "NumRotatableBonds",
)


def _compute_from_mol(mol: Mol) -> dict[str, float]:
    return {
        "MolWt": float(Descriptors.MolWt(mol)),
        "LogP": float(Descriptors.MolLogP(mol)),
        "NumHDonors": int(Lipinski.NumHDonors(mol)),
        "NumHAcceptors": int(Lipinski.NumHAcceptors(mol)),
        "TPSA": float(Descriptors.TPSA(mol)),
        "NumRotatableBonds": int(Lipinski.NumRotatableBonds(mol)),
    }


def compute_descriptors(smiles_or_mol: str | Mol | None) -> dict[str, float] | None:
    """Compute the Lipinski descriptor set.

    Accepts a SMILES string or an RDKit Mol. Returns None on invalid input.
    """
    if smiles_or_mol is None:
        return None
    if isinstance(smiles_or_mol, Mol):
        mol = smiles_or_mol
    else:
        mol = parse_smiles(smiles_or_mol)
        if mol is None:
            return None
    try:
        return _compute_from_mol(mol)
    except Exception:
        return None


def empty_descriptors() -> dict[str, float | None]:
    """Return a descriptor dict filled with Nones (used for missing/failed mols)."""
    return {k: None for k in DESCRIPTOR_KEYS}
