"""Hit selection.

Algorithm (v2 — replicate-aware, single-concentration filter):

  1. Drop rows missing numeric activity, numeric concentration, or compound id.
  2. Partition compounds by the number of unique concentrations tested:
       - single-concentration compounds (nunique == 1) are EXCLUDED from
         ranking and recorded for the report.
       - multi-concentration compounds (nunique >= 2) are eligible.
  3. For each eligible compound, take all replicate rows at its lowest
     tested concentration and aggregate:
         replicate_count = N
         mean_activity   = mean(value)
         std_activity    = stdev(value, ddof=1), or NaN when N < 2
  4. Sort eligible compounds by mean_activity in the requested direction
     ('ascending' = low values stronger, 'descending' = high values stronger)
     and keep the top N.

Returns a HitSelectionResult holding both the ranked-hit frame and the
removed-single-concentration frame so the caller can write both into the
report and the CSVs without re-deriving them.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

import pandas as pd

log = logging.getLogger(__name__)


REMOVED_COLS = (
    "compound_id",
    "compound_name",
    "tested_concentration",
    "replicate_count",
    "mean_activity",
    "std_activity",
)


@dataclass
class HitSelectionResult:
    """Output of :func:`select_hits`.

    `hits` is the ranked top-N frame. `removed_single_concentration` is
    one row per compound that was excluded because it was tested at only
    a single concentration. `n_eligible_compounds` and `n_total_compounds`
    are convenience counts used by the report.
    """
    hits: pd.DataFrame
    removed_single_concentration: pd.DataFrame
    n_total_compounds: int = 0
    n_eligible_compounds: int = 0
    n_removed_single_conc: int = 0
    extras: dict = field(default_factory=dict)


def _aggregate_at_concentration(group: pd.DataFrame) -> dict:
    """Return aggregates for a set of replicate rows."""
    n = int(len(group))
    mean_a = float(group["_activity_numeric"].mean())
    if n < 2:
        std_a: float = float("nan")
    else:
        std_a = float(group["_activity_numeric"].std(ddof=1))
    return {"replicate_count": n, "mean_activity": mean_a, "std_activity": std_a}


def select_hits(
    df: pd.DataFrame,
    *,
    top_n: int = 25,
    compound_id_col: str = "eos",
    activity_direction: str = "ascending",
) -> HitSelectionResult:
    """Pick top hits using the v2 algorithm described in the module docstring."""
    if activity_direction not in {"ascending", "descending"}:
        raise ValueError(
            f"activity_direction must be 'ascending' or 'descending', got {activity_direction!r}"
        )
    if compound_id_col not in df.columns:
        raise ValueError(f"compound_id_col {compound_id_col!r} not in dataframe")

    work = df.dropna(
        subset=["_activity_numeric", "_concentration_numeric", compound_id_col]
    ).copy()

    if work.empty:
        empty_hits = work.head(0)
        empty_removed = pd.DataFrame(columns=list(REMOVED_COLS))
        log.warning("No usable rows — returning empty hit list.")
        return HitSelectionResult(
            hits=empty_hits,
            removed_single_concentration=empty_removed,
            n_total_compounds=0,
            n_eligible_compounds=0,
            n_removed_single_conc=0,
        )

    # --- Step 2: partition by number of unique concentrations per compound.
    n_unique_conc = (
        work.groupby(compound_id_col)["_concentration_numeric"].nunique()
    )
    single_ids = n_unique_conc[n_unique_conc == 1].index
    multi_ids = n_unique_conc[n_unique_conc >= 2].index
    n_total = int(n_unique_conc.size)

    # --- Build the removed-single-concentration frame (kept verbatim for report).
    removed_records: list[dict] = []
    if len(single_ids) > 0:
        single = work[work[compound_id_col].isin(single_ids)]
        for cid, g in single.groupby(compound_id_col, sort=True):
            agg = _aggregate_at_concentration(g)
            tested_conc = float(g["_concentration_numeric"].iloc[0])
            cn = ""
            if "compound_name" in g.columns:
                cn = g["compound_name"].iloc[0] if pd.notna(g["compound_name"].iloc[0]) else ""
            removed_records.append({
                "compound_id": cid,
                "compound_name": cn,
                "tested_concentration": tested_conc,
                "replicate_count": agg["replicate_count"],
                "mean_activity": agg["mean_activity"],
                "std_activity": agg["std_activity"],
            })
    removed_df = (
        pd.DataFrame(removed_records, columns=list(REMOVED_COLS))
        if removed_records
        else pd.DataFrame(columns=list(REMOVED_COLS))
    )

    # --- Step 3: aggregate eligible compounds at their lowest concentration.
    if len(multi_ids) == 0:
        log.warning(
            "All %d compounds have a single concentration — no eligible hits.",
            n_total,
        )
        return HitSelectionResult(
            hits=work.head(0),
            removed_single_concentration=removed_df,
            n_total_compounds=n_total,
            n_eligible_compounds=0,
            n_removed_single_conc=int(len(single_ids)),
        )

    eligible = work[work[compound_id_col].isin(multi_ids)].copy()
    eligible["_min_conc_per_compound"] = eligible.groupby(compound_id_col)[
        "_concentration_numeric"
    ].transform("min")
    at_min = eligible[
        eligible["_concentration_numeric"] == eligible["_min_conc_per_compound"]
    ].copy()

    # Per-compound aggregates.
    agg_records: list[dict] = []
    metadata_records: list[dict] = []
    metadata_cols = [c for c in ("compound_name", "smiles", "canonical_smiles", "inchikey") if c in at_min.columns]
    for cid, g in at_min.groupby(compound_id_col, sort=True):
        agg = _aggregate_at_concentration(g)
        rec = {
            compound_id_col: cid,
            "selected_concentration": float(g["_concentration_numeric"].iloc[0]),
            "replicate_count": agg["replicate_count"],
            "mean_activity": agg["mean_activity"],
            "std_activity": agg["std_activity"],
        }
        agg_records.append(rec)
        meta = {compound_id_col: cid}
        for c in metadata_cols:
            v = g[c].iloc[0]
            meta[c] = "" if pd.isna(v) else v
        metadata_records.append(meta)

    per_compound = pd.DataFrame(agg_records).merge(
        pd.DataFrame(metadata_records), on=compound_id_col, how="left"
    )

    # --- Step 4: sort and take top N.
    ascending = activity_direction == "ascending"
    per_compound = (
        per_compound.sort_values(
            by=["mean_activity", compound_id_col],
            ascending=[ascending, True],
            kind="mergesort",
        )
        .head(top_n)
        .reset_index(drop=True)
    )
    per_compound["rank"] = range(1, len(per_compound) + 1)
    # Backward-compatible aliases of mean_activity at the selected dose.
    per_compound["selected_activity"] = per_compound["mean_activity"]
    per_compound["value"] = per_compound["mean_activity"]

    log.info(
        "Hits: %d (direction=%s); eligible compounds: %d / %d; removed (single conc): %d",
        len(per_compound),
        activity_direction,
        int(len(multi_ids)),
        n_total,
        int(len(single_ids)),
    )

    return HitSelectionResult(
        hits=per_compound,
        removed_single_concentration=removed_df,
        n_total_compounds=n_total,
        n_eligible_compounds=int(len(multi_ids)),
        n_removed_single_conc=int(len(single_ids)),
    )


def select_hits_ic50(
    df: pd.DataFrame,
    *,
    top_n: int = 50,
    compound_id_col: str = "eos",
) -> HitSelectionResult:
    """Pick the top N compounds ranked by ascending IC50 (lower = more potent).

    Algorithm:
      1. Drop rows missing a numeric IC50 or compound ID.
      2. If a compound appears more than once, keep the row with the lowest IC50.
      3. Sort ascending by IC50, then alphabetically by compound ID to break ties.
      4. Keep the top N.

    Returns a :class:`HitSelectionResult` whose ``removed_single_concentration``
    frame is always empty (the IC50 format has no concentration-filter concept).
    The ``mean_activity`` / ``selected_activity`` / ``value`` fields in the hits
    frame are all set to the IC50 value for downstream compatibility with the
    existing analogue-search and report stages.
    """
    work = df.dropna(subset=["_ic50_numeric", compound_id_col]).copy()

    if work.empty:
        log.warning("No usable rows — returning empty hit list.")
        return HitSelectionResult(
            hits=work.head(0),
            removed_single_concentration=pd.DataFrame(columns=list(REMOVED_COLS)),
            n_total_compounds=0,
            n_eligible_compounds=0,
            n_removed_single_conc=0,
        )

    n_total = int(work[compound_id_col].nunique())

    # Deduplicate: if a compound appears more than once, keep the best IC50 row.
    work = (
        work.sort_values("_ic50_numeric")
        .drop_duplicates(subset=[compound_id_col], keep="first")
    )

    ranked = (
        work.sort_values(
            by=["_ic50_numeric", compound_id_col],
            ascending=[True, True],
            kind="mergesort",
        )
        .head(top_n)
        .reset_index(drop=True)
    )

    ranked["rank"] = range(1, len(ranked) + 1)
    # Aliases expected by the analogue-search and report stages.
    ranked["mean_activity"] = ranked["_ic50_numeric"]
    ranked["selected_activity"] = ranked["_ic50_numeric"]
    ranked["value"] = ranked["_ic50_numeric"]
    ranked["selected_concentration"] = float("nan")
    ranked["replicate_count"] = 1
    ranked["std_activity"] = float("nan")

    log.info(
        "IC50 hit selection: kept %d / %d compounds (top %d by ascending IC50).",
        len(ranked), n_total, top_n,
    )

    return HitSelectionResult(
        hits=ranked,
        removed_single_concentration=pd.DataFrame(columns=list(REMOVED_COLS)),
        n_total_compounds=n_total,
        n_eligible_compounds=n_total,
        n_removed_single_conc=0,
    )


def select_hits_ic50(
    df: pd.DataFrame,
    *,
    top_n: int = 50,
    compound_id_col: str = "eos",
) -> HitSelectionResult:
    """Pick the top N compounds ranked by ascending IC50 (lower = more potent).

    Algorithm:
      1. Drop rows missing a numeric IC50 or compound ID.
      2. If a compound appears more than once, keep the row with the lowest IC50.
      3. Sort ascending by IC50, then alphabetically by compound ID to break ties.
      4. Keep the top N.

    Returns a HitSelectionResult whose removed_single_concentration frame is
    always empty (no concentration-filter concept in IC50 format). The
    mean_activity / selected_activity / value fields are all set to the IC50
    value for downstream compatibility with the analogue-search and report stages.
    """
    work = df.dropna(subset=["_ic50_numeric", compound_id_col]).copy()

    if work.empty:
        log.warning("No usable rows -- returning empty hit list.")
        return HitSelectionResult(
            hits=work.head(0),
            removed_single_concentration=pd.DataFrame(columns=list(REMOVED_COLS)),
            n_total_compounds=0,
            n_eligible_compounds=0,
            n_removed_single_conc=0,
        )

    n_total = int(work[compound_id_col].nunique())

    # Deduplicate: keep the best (lowest) IC50 row per compound.
    work = (
        work.sort_values("_ic50_numeric")
        .drop_duplicates(subset=[compound_id_col], keep="first")
    )

    ranked = (
        work.sort_values(
            by=["_ic50_numeric", compound_id_col],
            ascending=[True, True],
            kind="mergesort",
        )
        .head(top_n)
        .reset_index(drop=True)
    )

    ranked["rank"] = range(1, len(ranked) + 1)
    # Aliases expected by the analogue-search and report stages.
    ranked["mean_activity"] = ranked["_ic50_numeric"]
    ranked["selected_activity"] = ranked["_ic50_numeric"]
    ranked["value"] = ranked["_ic50_numeric"]
    ranked["selected_concentration"] = float("nan")
    ranked["replicate_count"] = 1
    ranked["std_activity"] = float("nan")

    log.info(
        "IC50 hit selection: kept %d / %d compounds (top %d by ascending IC50).",
        len(ranked), n_total, top_n,
    )

    return HitSelectionResult(
        hits=ranked,
        removed_single_concentration=pd.DataFrame(columns=list(REMOVED_COLS)),
        n_total_compounds=n_total,
        n_eligible_compounds=n_total,
        n_removed_single_conc=0,
    )

