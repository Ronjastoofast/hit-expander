"""CSV loaders for the ECBD screen and the candidate analogue library.

Both loaders standardise SMILES (parse + canonicalise) and drop rows whose
SMILES doesn't parse, returning the count of dropped rows alongside the frame.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from .standardise import to_canonical_smiles

log = logging.getLogger(__name__)


# ---- Screening file ---------------------------------------------------------


REQUIRED_SCREEN_COLS = (
    "eos",
    "smiles",
    "concentration",
    "activity",
)
"""Columns that must be present (or have user-mapped equivalents)."""


@dataclass
class ScreeningLoad:
    df: pd.DataFrame  # columns include canonical_smiles
    n_raw_rows: int
    n_dropped_invalid_smiles: int
    n_unique_compounds: int


def load_screening_csv(
    path: str | Path,
    *,
    smiles_col: str = "smiles",
    activity_col: str = "activity",
    concentration_col: str = "concentration",
    compound_id_col: str = "eos",
) -> ScreeningLoad:
    """Load the ECBD screening CSV, standardise SMILES, drop unparseables.

    The activity column is coerced to numeric; rows that fail to coerce are
    NOT dropped here (hit selection drops NaN activity later) so the dropped
    count reported is strictly about invalid SMILES, matching SPEC.md.
    """
    path = Path(path)
    df = pd.read_csv(path)
    n_raw = len(df)

    missing = [c for c in (smiles_col, activity_col, concentration_col, compound_id_col) if c not in df.columns]
    if missing:
        raise ValueError(
            f"Screening file {path} is missing required columns: {missing}. "
            f"Found: {list(df.columns)}"
        )

    df["canonical_smiles"] = df[smiles_col].map(to_canonical_smiles)
    n_dropped = int(df["canonical_smiles"].isna().sum())
    df = df.loc[df["canonical_smiles"].notna()].copy()

    # Coerce activity to numeric; preserve original column too.
    df["_activity_numeric"] = pd.to_numeric(df[activity_col], errors="coerce")
    df["_concentration_numeric"] = pd.to_numeric(df[concentration_col], errors="coerce")

    n_unique = df[compound_id_col].nunique()

    log.info(
        "Loaded screening file %s: %d raw rows, %d dropped (invalid SMILES), %d unique compounds",
        path, n_raw, n_dropped, n_unique,
    )

    return ScreeningLoad(
        df=df.reset_index(drop=True),
        n_raw_rows=n_raw,
        n_dropped_invalid_smiles=n_dropped,
        n_unique_compounds=int(n_unique),
    )


# ---- Candidate library ------------------------------------------------------


@dataclass
class CandidateLoad:
    df: pd.DataFrame  # columns include canonical_smiles, candidate_id, candidate_name, source
    n_raw_rows: int
    n_dropped_invalid_smiles: int


def load_candidate_csv(
    path: str | Path,
    *,
    smiles_col: str = "smiles",
    id_col: str | None = None,
    name_col: str | None = None,
    source_col: str | None = None,
) -> CandidateLoad:
    """Load the candidate analogue library and standardise SMILES.

    `id_col`, `name_col`, `source_col` are optional. If not given (or absent
    in the file) sensible placeholders are filled in:
      - candidate_id   → "CAND-{row index}"
      - candidate_name → empty string
      - source         → file stem
    """
    path = Path(path)
    df = pd.read_csv(path)
    n_raw = len(df)

    if smiles_col not in df.columns:
        raise ValueError(
            f"Candidate file {path} is missing SMILES column '{smiles_col}'. "
            f"Found: {list(df.columns)}"
        )

    df["canonical_smiles"] = df[smiles_col].map(to_canonical_smiles)
    n_dropped = int(df["canonical_smiles"].isna().sum())
    df = df.loc[df["canonical_smiles"].notna()].copy().reset_index(drop=True)

    # candidate_id
    if id_col and id_col in df.columns:
        df["candidate_id"] = df[id_col].astype(str)
    elif "id" in df.columns:
        df["candidate_id"] = df["id"].astype(str)
    elif "zinc_id" in df.columns:
        df["candidate_id"] = df["zinc_id"].astype(str)
    else:
        df["candidate_id"] = [f"CAND-{i:06d}" for i in range(len(df))]

    # candidate_name
    if name_col and name_col in df.columns:
        df["candidate_name"] = df[name_col].fillna("").astype(str)
    elif "name" in df.columns:
        df["candidate_name"] = df["name"].fillna("").astype(str)
    elif "compound_name" in df.columns:
        df["candidate_name"] = df["compound_name"].fillna("").astype(str)
    else:
        df["candidate_name"] = ""

    # source
    if source_col and source_col in df.columns:
        df["source"] = df[source_col].fillna("").astype(str)
    elif "source" in df.columns:
        df["source"] = df["source"].fillna("").astype(str)
    elif "vendor" in df.columns:
        df["source"] = df["vendor"].fillna("").astype(str)
    else:
        df["source"] = path.stem

    log.info(
        "Loaded candidate file %s: %d raw rows, %d dropped (invalid SMILES)",
        path, n_raw, n_dropped,
    )

    return CandidateLoad(
        df=df,
        n_raw_rows=n_raw,
        n_dropped_invalid_smiles=n_dropped,
    )


# ---- IC50 results file ------------------------------------------------------


@dataclass
class IC50Load:
    df: pd.DataFrame  # columns include canonical_smiles, _ic50_numeric, plus originals
    n_raw_rows: int
    n_dropped_invalid_smiles: int
    n_unique_compounds: int


def load_ic50_csv(
    path: str | Path,
    *,
    smiles_col: str = "smiles",
    ic50_col: str = "IC50",
    compound_id_col: str = "eos",
) -> IC50Load:
    """Load an IC50 results CSV (one row per compound), standardise SMILES.

    Expected columns: ``eos``, ``smiles``, ``IC50``.  Extra columns (logIC50,
    r2, fit_success, …) are carried through unchanged so they are available for
    inspection even though the pipeline only uses the three required columns.

    Rows whose SMILES fails to parse are dropped and counted.  Rows whose IC50
    cannot be coerced to a float are left in the frame (hit selection drops NaN
    IC50 values later).
    """
    path = Path(path)
    df = pd.read_csv(path)
    n_raw = len(df)

    missing = [c for c in (smiles_col, ic50_col, compound_id_col) if c not in df.columns]
    if missing:
        raise ValueError(
            f"IC50 file {path} is missing required columns: {missing}. "
            f"Found: {list(df.columns)}"
        )

    df["canonical_smiles"] = df[smiles_col].map(to_canonical_smiles)
    n_dropped = int(df["canonical_smiles"].isna().sum())
    df = df.loc[df["canonical_smiles"].notna()].copy()

    df["_ic50_numeric"] = pd.to_numeric(df[ic50_col], errors="coerce")
    n_unique = df[compound_id_col].nunique()

    log.info(
        "Loaded IC50 file %s: %d raw rows, %d dropped (invalid SMILES), %d unique compounds",
        path, n_raw, n_dropped, n_unique,
    )

    return IC50Load(
        df=df.reset_index(drop=True),
        n_raw_rows=n_raw,
        n_dropped_invalid_smiles=n_dropped,
        n_unique_compounds=int(n_unique),
    )
