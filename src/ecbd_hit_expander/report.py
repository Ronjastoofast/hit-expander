"""Render the small Markdown summary report."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd


@dataclass
class ReportInputs:
    screening_path: Path
    candidate_path: Path
    n_raw_screening_rows: int
    n_valid_screening_molecules: int
    n_unique_compounds: int
    n_selected_hits: int
    n_candidate_molecules: int
    n_analogues_returned: int
    selected_concentrations: list[float]
    activity_col: str = "activity"
    activity_direction: str = "ascending"
    n_total_compounds: int = 0
    n_eligible_compounds: int = 0
    n_removed_single_conc: int = 0
    removed_single_conc_records: list[dict] = field(default_factory=list)
    ic50_mode: bool = False  # when True, suppress concentration-based sections


def _polarity_note(activity_col: str, activity_direction: str) -> str:
    if activity_direction == "ascending":
        return (
            "Activity column: `" + activity_col + "`, direction: **ascending**. "
            "Lower values are treated as stronger inhibition. If your file "
            "uses the opposite convention, rerun with "
            "`--activity-direction descending`."
        )
    return (
        "Activity column: `" + activity_col + "`, direction: **descending**. "
        "Higher values are treated as stronger / more potent. Switch back "
        "to `--activity-direction ascending` if low values mean stronger "
        "inhibition in your data."
    )


_RANKING_NOTE = (
    "Hits are selected from compounds tested at **two or more** unique "
    "concentrations. For each eligible compound, all replicate rows at that "
    "compound's lowest tested concentration are aggregated to a "
    "`mean_activity` and `std_activity` (sample standard deviation, "
    "`ddof=1`). Compounds are ranked by `mean_activity`. `std_activity` is "
    "left empty when only one replicate exists at the selected dose. "
    "Compounds tested at a single concentration are excluded from ranking "
    "and reported separately below."
)

_IC50_RANKING_NOTE = (
    "Hits are selected by sorting all compounds by their pre-computed IC50 value "
    "in **ascending** order (lower IC50 = more potent). The top N compounds "
    "by IC50 are used as query structures for analogue search. No dose-response "
    "aggregation or single-concentration filtering is applied because IC50 is "
    "already a per-compound summary statistic."
)

_LIMITATIONS = (
    "This is a Morgan-fingerprint / Tanimoto structural analogue search. "
    "It is not a prediction of biological activity, ADMET, or a purchase "
    "recommendation. Tanimoto similarity is a structural heuristic; close "
    "neighbours of a hit may have very different on-target behaviour. The "
    "candidate list is taken at face value from the input file with no "
    "live vendor/purchasability check. No salt stripping, tautomer "
    "canonicalisation, or stereo handling is performed."
)


def _fmt_num(x, ndigits: int = 4) -> str:
    """Format numbers for the markdown table; show empty string for NaN/None."""
    if x is None:
        return ""
    try:
        f = float(x)
    except (TypeError, ValueError):
        return str(x)
    if math.isnan(f):
        return ""
    if f == int(f):
        return str(int(f))
    return "{:.{}g}".format(f, ndigits)


def _removed_table(records: list[dict]) -> list[str]:
    if not records:
        return ["_(none)_"]
    header = "| eos | compound_name | tested_concentration | replicate_count | mean_activity | std_activity |"
    sep = "|---|---|---:|---:|---:|---:|"
    body: list[str] = [header, sep]
    for r in records:
        body.append(
            "| {eos} | {name} | {tc} | {rc} | {mean} | {std} |".format(
                eos=r.get("eos", ""),
                name=(r.get("compound_name") or "").replace("|", "\\|"),
                tc=_fmt_num(r.get("tested_concentration")),
                rc=_fmt_num(r.get("replicate_count")),
                mean=_fmt_num(r.get("mean_activity")),
                std=_fmt_num(r.get("std_activity")),
            )
        )
    return body


def write_report(out_path: Path, inputs: ReportInputs) -> None:
    L: list[str] = []
    L.append("# ECBD Hit Expander - Run report\n")
    L.append("## Inputs\n")
    L.append("- Screening file: `" + str(inputs.screening_path) + "`")
    L.append("- Candidate library: `" + str(inputs.candidate_path) + "`\n")
    L.append("## Counts\n")
    L.append("- Raw input rows: **" + str(inputs.n_raw_screening_rows) + "**")
    L.append("- Valid molecules (parseable SMILES): **" + str(inputs.n_valid_screening_molecules) + "**")
    L.append("- Unique compounds: **" + str(inputs.n_unique_compounds) + "**")

    if inputs.ic50_mode:
        L.append("- Selected hits (lowest IC50): **" + str(inputs.n_selected_hits) + "**")
    else:
        L.append("- Eligible compounds (tested at >=2 concentrations): **" + str(inputs.n_eligible_compounds) + "**")
        L.append("- Removed single-concentration compounds: **" + str(inputs.n_removed_single_conc) + "**")
        L.append("- Selected hits: **" + str(inputs.n_selected_hits) + "**")

    L.append("- Candidate molecules: **" + str(inputs.n_candidate_molecules) + "**")
    L.append("- Analogue rows returned: **" + str(inputs.n_analogues_returned) + "**\n")

    L.append("## Ranking\n")
    if inputs.ic50_mode:
        L.append(_IC50_RANKING_NOTE + "\n")
    else:
        if inputs.selected_concentrations:
            s = pd.Series(inputs.selected_concentrations)
            L.append("### Selected concentrations among hits\n")
            L.append("- Min: **" + str(float(s.min())) + "**")
            L.append("- Max: **" + str(float(s.max())) + "**")
            L.append("- Unique values: **" + str(int(s.nunique())) + "**\n")
        L.append(_RANKING_NOTE + "\n")

    if not inputs.ic50_mode:
        L.append("## Polarity\n")
        L.append(_polarity_note(inputs.activity_col, inputs.activity_direction) + "\n")

        L.append("## Removed single-concentration compounds\n")
        if inputs.n_total_compounds > 0:
            n_removed = inputs.n_removed_single_conc
            n_total = inputs.n_total_compounds
            pct = 100.0 * n_removed / n_total
            msg = (
                "**" + str(n_removed) + "** of **" + str(n_total) + "** compounds "
                "(**" + "{:.1f}".format(pct) + "%**) were tested at only one unique "
                "concentration and were excluded from hit ranking and analogue "
                "search. They are listed below for inspection.\n"
            )
            L.append(msg)
        else:
            L.append("No compounds were processed, so none were removed.\n")
        L.extend(_removed_table(inputs.removed_single_conc_records))
        L.append("")

    L.append("## Limitations\n")
    L.append(_LIMITATIONS)

    out_path.write_text("\n".join(L) + "\n", encoding="utf-8")
