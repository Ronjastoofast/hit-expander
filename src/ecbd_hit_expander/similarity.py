"""Morgan fingerprints + Tanimoto similarity.

Uses ``rdkit.Chem.rdFingerprintGenerator.GetMorganGenerator`` (the modern
non-deprecated API) at radius=2, nBits=2048.
"""

from __future__ import annotations

import logging

from rdkit import DataStructs
from rdkit.Chem import Mol, rdFingerprintGenerator

from .standardise import parse_smiles

log = logging.getLogger(__name__)

MORGAN_RADIUS = 2
MORGAN_NBITS = 2048

_GENERATOR = rdFingerprintGenerator.GetMorganGenerator(
    radius=MORGAN_RADIUS, fpSize=MORGAN_NBITS
)


def fingerprint(mol_or_smiles: str | Mol | None):
    """Return an RDKit ExplicitBitVect Morgan fingerprint, or None on bad input."""
    if mol_or_smiles is None:
        return None
    if isinstance(mol_or_smiles, Mol):
        mol = mol_or_smiles
    else:
        mol = parse_smiles(mol_or_smiles)
    if mol is None:
        return None
    return _GENERATOR.GetFingerprint(mol)


def fingerprints_for_smiles(smiles_iter):
    """Map an iterable of SMILES to fingerprints (None for failures)."""
    return [fingerprint(s) for s in smiles_iter]


def top_k_analogues(
    hit_smiles: str,
    candidate_smiles: list[str],
    candidate_fps: list,
    *,
    top_k: int = 50,
    exclude_exact_match: bool = True,
) -> list[tuple[int, float]]:
    """Return [(candidate_index, tanimoto), ...] sorted desc by similarity, top K.

    Parameters
    ----------
    hit_smiles:
        Canonical SMILES of the hit. Used both for fingerprinting and for
        excluding identical-canonical-smiles candidates.
    candidate_smiles, candidate_fps:
        Parallel lists. ``candidate_fps`` may contain ``None`` for entries
        whose SMILES failed to fingerprint; those are skipped.
    top_k:
        Maximum number of analogues to return.
    exclude_exact_match:
        If True (default), skip candidates whose canonical SMILES equals the
        hit's canonical SMILES.
    """
    hit_fp = fingerprint(hit_smiles)
    if hit_fp is None:
        return []

    scored: list[tuple[int, float]] = []
    for idx, (cs, fp) in enumerate(zip(candidate_smiles, candidate_fps, strict=True)):
        if fp is None:
            continue
        if exclude_exact_match and cs == hit_smiles:
            continue
        sim = DataStructs.TanimotoSimilarity(hit_fp, fp)
        scored.append((idx, float(sim)))

    scored.sort(key=lambda x: (-x[1], x[0]))
    return scored[:top_k]
