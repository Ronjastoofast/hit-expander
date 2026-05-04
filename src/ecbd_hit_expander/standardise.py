"""Minimal RDKit SMILES standardisation.

Per SPEC.md: parse + canonicalise only. No salt stripping, no charge
neutralisation, no tautomer enumeration, no stereochemistry changes.
Invalid or empty SMILES return None.
"""

from __future__ import annotations

from rdkit import Chem, RDLogger
from rdkit.Chem import Mol

# RDKit logs parser failures to stderr by default; silence the noisy ones —
# we count and report failures ourselves.
RDLogger.DisableLog("rdApp.*")


def parse_smiles(smiles: str | None) -> Mol | None:
    """Parse a SMILES string into an RDKit Mol, or None on failure."""
    if smiles is None:
        return None
    if not isinstance(smiles, str):
        return None
    s = smiles.strip()
    if not s:
        return None
    try:
        mol = Chem.MolFromSmiles(s)
    except Exception:
        return None
    return mol  # MolFromSmiles already returns None on parse failure


def to_canonical_smiles(smiles: str | None) -> str | None:
    """Return RDKit canonical SMILES for `smiles`, or None on failure."""
    mol = parse_smiles(smiles)
    if mol is None:
        return None
    try:
        return Chem.MolToSmiles(mol)
    except Exception:
        return None
