"""End-to-end CLI pipeline: load -> standardise -> hits -> similarity -> outputs."""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import click
import pandas as pd

from .descriptors import DESCRIPTOR_KEYS, compute_descriptors, empty_descriptors
from .hits import HitSelectionResult, select_hits, select_hits_ic50
from .io import load_candidate_csv, load_ic50_csv, load_screening_csv
from .report import ReportInputs, write_report
from .similarity import fingerprint, fingerprints_for_smiles, top_k_analogues

log = logging.getLogger("ecbd_hit_expander")


HITS_OUT_COLS = [
    "rank",
    "eos",
    "compound_name",
    "smiles",
    "canonical_smiles",
    "inchikey",
    "selected_concentration",
    "replicate_count",
    "mean_activity",
    "std_activity",
    "selected_activity",
    "value",
]

ANALOGUES_OUT_COLS = [
    "hit_rank",
    "hit_eos",
    "hit_compound_name",
    "hit_canonical_smiles",
    "hit_activity",
    "hit_mean_activity",
    "hit_std_activity",
    "hit_concentration",
    "candidate_id",
    "candidate_name",
    "candidate_canonical_smiles",
    "tanimoto_similarity",
    *DESCRIPTOR_KEYS,
    "source",
]


def _setup_logging(verbose: bool) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
        stream=sys.stderr,
    )


def _build_hits_df(hits: pd.DataFrame, compound_id_col: str) -> pd.DataFrame:
    out = pd.DataFrame()
    out["rank"] = hits["rank"]
    out["eos"] = hits[compound_id_col]
    out["compound_name"] = hits["compound_name"] if "compound_name" in hits.columns else ""
    out["smiles"] = hits["smiles"] if "smiles" in hits.columns else hits["canonical_smiles"]
    out["canonical_smiles"] = hits["canonical_smiles"]
    out["inchikey"] = hits["inchikey"] if "inchikey" in hits.columns else ""
    out["selected_concentration"] = hits["selected_concentration"]
    out["replicate_count"] = hits["replicate_count"]
    out["mean_activity"] = hits["mean_activity"]
    out["std_activity"] = hits["std_activity"]
    out["selected_activity"] = hits["selected_activity"]
    out["value"] = hits["value"]
    return out[HITS_OUT_COLS]


def _build_analogues_df(
    hits: pd.DataFrame,
    candidate_df: pd.DataFrame,
    candidate_fps: list,
    *,
    compound_id_col: str,
    top_analogues: int,
) -> pd.DataFrame:
    candidate_smiles = candidate_df["canonical_smiles"].tolist()
    rows: list[dict] = []
    for _, hit in hits.iterrows():
        hit_smiles = hit["canonical_smiles"]
        scored = top_k_analogues(
            hit_smiles=hit_smiles,
            candidate_smiles=candidate_smiles,
            candidate_fps=candidate_fps,
            top_k=top_analogues,
            exclude_exact_match=True,
        )
        for cand_idx, sim in scored:
            cand = candidate_df.iloc[cand_idx]
            desc = compute_descriptors(cand["canonical_smiles"]) or empty_descriptors()
            rows.append({
                "hit_rank": int(hit["rank"]),
                "hit_eos": hit[compound_id_col],
                "hit_compound_name": hit.get("compound_name", "") or "",
                "hit_canonical_smiles": hit_smiles,
                "hit_activity": hit["mean_activity"],
                "hit_mean_activity": hit["mean_activity"],
                "hit_std_activity": hit["std_activity"],
                "hit_concentration": hit["selected_concentration"],
                "candidate_id": cand["candidate_id"],
                "candidate_name": cand["candidate_name"],
                "candidate_canonical_smiles": cand["canonical_smiles"],
                "tanimoto_similarity": sim,
                **desc,
                "source": cand["source"],
            })
    if not rows:
        return pd.DataFrame(columns=ANALOGUES_OUT_COLS)
    return pd.DataFrame(rows)[ANALOGUES_OUT_COLS]


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option("--screening-file", required=True,
              type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--candidate-file", required=True,
              type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--candidate-smiles-col", default="smiles", show_default=True)
@click.option("--candidate-id-col", default=None)
@click.option("--candidate-name-col", default=None)
@click.option("--candidate-source-col", default=None)
@click.option("--smiles-col", default="smiles", show_default=True)
@click.option("--activity-col", default="activity", show_default=True,
              help="Override with 'value' if 'activity' is categorical in your file.")
@click.option("--concentration-col", default="concentration", show_default=True)
@click.option("--compound-id-col", default="eos", show_default=True)
@click.option("--activity-direction", default="ascending", show_default=True,
              type=click.Choice(["ascending", "descending"]),
              help="ascending = low values stronger; descending = high values stronger.")
@click.option("--output-dir", default="reports", show_default=True, type=click.Path(path_type=Path))
@click.option("--top-hits", default=25, show_default=True, type=int)
@click.option("--top-analogues", default=50, show_default=True, type=int)
@click.option("--verbose", is_flag=True, default=False)
def main(
    screening_file: Path,
    candidate_file: Path,
    candidate_smiles_col: str,
    candidate_id_col: str | None,
    candidate_name_col: str | None,
    candidate_source_col: str | None,
    smiles_col: str,
    activity_col: str,
    concentration_col: str,
    compound_id_col: str,
    activity_direction: str,
    output_dir: Path,
    top_hits: int,
    top_analogues: int,
    verbose: bool,
) -> None:
    _setup_logging(verbose)
    output_dir.mkdir(parents=True, exist_ok=True)

    screen = load_screening_csv(
        screening_file,
        smiles_col=smiles_col,
        activity_col=activity_col,
        concentration_col=concentration_col,
        compound_id_col=compound_id_col,
    )

    sel: HitSelectionResult = select_hits(
        screen.df,
        top_n=top_hits,
        compound_id_col=compound_id_col,
        activity_direction=activity_direction,
    )
    hits = sel.hits
    log.info("Hits selected: %d", len(hits))

    cands = load_candidate_csv(
        candidate_file,
        smiles_col=candidate_smiles_col,
        id_col=candidate_id_col,
        name_col=candidate_name_col,
        source_col=candidate_source_col,
    )
    candidate_fps = fingerprints_for_smiles(cands.df["canonical_smiles"].tolist())
    n_cand_fps = sum(1 for fp in candidate_fps if fp is not None)
    log.info("Fingerprinted %d / %d candidates", n_cand_fps, len(cands.df))

    hits_out = _build_hits_df(hits, compound_id_col=compound_id_col)
    desc_rows = []
    for s in hits_out["canonical_smiles"]:
        desc_rows.append(compute_descriptors(s) or empty_descriptors())
    hits_out = pd.concat(
        [hits_out.reset_index(drop=True), pd.DataFrame(desc_rows)], axis=1
    )

    _ = [fingerprint(s) for s in hits_out["canonical_smiles"].tolist()]

    analogues_out = _build_analogues_df(
        hits=hits,
        candidate_df=cands.df,
        candidate_fps=candidate_fps,
        compound_id_col=compound_id_col,
        top_analogues=top_analogues,
    )

    hits_path = output_dir / "hits.csv"
    analogues_path = output_dir / "analogues.csv"
    report_path = output_dir / "report.md"

    hits_out.to_csv(hits_path, index=False)
    analogues_out.to_csv(analogues_path, index=False)

    selected_concs = hits["selected_concentration"].dropna().tolist() if "selected_concentration" in hits.columns else []

    # Build the removed-single-concentration records list for the report.
    removed_records: list[dict] = []
    for _, r in sel.removed_single_concentration.iterrows():
        removed_records.append({
            "eos": r["compound_id"],
            "compound_name": r["compound_name"],
            "tested_concentration": r["tested_concentration"],
            "replicate_count": int(r["replicate_count"]),
            "mean_activity": r["mean_activity"],
            "std_activity": r["std_activity"],
        })

    write_report(
        report_path,
        ReportInputs(
            screening_path=screening_file,
            candidate_path=candidate_file,
            n_raw_screening_rows=screen.n_raw_rows,
            n_valid_screening_molecules=len(screen.df),
            n_unique_compounds=screen.n_unique_compounds,
            n_selected_hits=len(hits),
            n_candidate_molecules=len(cands.df),
            n_analogues_returned=len(analogues_out),
            selected_concentrations=[float(c) for c in selected_concs],
            activity_col=activity_col,
            activity_direction=activity_direction,
            n_total_compounds=sel.n_total_compounds,
            n_eligible_compounds=sel.n_eligible_compounds,
            n_removed_single_conc=sel.n_removed_single_conc,
            removed_single_conc_records=removed_records,
        ),
    )

    click.echo(f"Wrote {hits_path}")
    click.echo(f"Wrote {analogues_path}")
    click.echo(f"Wrote {report_path}")


# ---------------------------------------------------------------------------
# IC50 pipeline
# ---------------------------------------------------------------------------

HITS_OUT_COLS_IC50 = [
    "rank",
    "eos",
    "smiles",
    "canonical_smiles",
    "ic50",
    *DESCRIPTOR_KEYS,
]


def _build_hits_df_ic50(hits: pd.DataFrame, compound_id_col: str) -> pd.DataFrame:
    """Assemble the hits output frame for IC50-mode runs."""
    out = pd.DataFrame()
    out["rank"] = hits["rank"]
    out["eos"] = hits[compound_id_col]
    out["smiles"] = hits["smiles"] if "smiles" in hits.columns else hits["canonical_smiles"]
    out["canonical_smiles"] = hits["canonical_smiles"]
    out["ic50"] = hits["_ic50_numeric"]
    desc_rows = [compute_descriptors(s) or empty_descriptors() for s in out["canonical_smiles"]]
    out = pd.concat([out.reset_index(drop=True), pd.DataFrame(desc_rows)], axis=1)
    return out[HITS_OUT_COLS_IC50]


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option("--ic50-file", required=True,
              type=click.Path(exists=True, dir_okay=False, path_type=Path),
              help="IC50 results CSV (columns: eos, smiles, IC50).")
@click.option("--candidate-file", required=True,
              type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--candidate-smiles-col", default="smiles", show_default=True)
@click.option("--candidate-id-col", default=None)
@click.option("--candidate-name-col", default=None)
@click.option("--candidate-source-col", default=None)
@click.option("--smiles-col", default="smiles", show_default=True)
@click.option("--ic50-col", default="IC50", show_default=True,
              help="Column name for IC50 values in the input file.")
@click.option("--compound-id-col", default="eos", show_default=True)
@click.option("--output-dir", default="reports", show_default=True, type=click.Path(path_type=Path))
@click.option("--top-hits", default=50, show_default=True, type=int,
              help="Number of lowest-IC50 compounds to use as query hits.")
@click.option("--top-analogues", default=50, show_default=True, type=int)
@click.option("--verbose", is_flag=True, default=False)
def main_ic50(
    ic50_file: Path,
    candidate_file: Path,
    candidate_smiles_col: str,
    candidate_id_col: str | None,
    candidate_name_col: str | None,
    candidate_source_col: str | None,
    smiles_col: str,
    ic50_col: str,
    compound_id_col: str,
    output_dir: Path,
    top_hits: int,
    top_analogues: int,
    verbose: bool,
) -> None:
    """Run the hit-expander pipeline using pre-computed IC50 values.

    Compounds are ranked by ascending IC50 (lower = more potent) and the top
    ``--top-hits`` (default 50) are used as query structures for analogue
    search against the candidate library.
    """
    _setup_logging(verbose)
    output_dir.mkdir(parents=True, exist_ok=True)

    screen = load_ic50_csv(
        ic50_file,
        smiles_col=smiles_col,
        ic50_col=ic50_col,
        compound_id_col=compound_id_col,
    )

    sel: HitSelectionResult = select_hits_ic50(
        screen.df,
        top_n=top_hits,
        compound_id_col=compound_id_col,
    )
    hits = sel.hits
    log.info("Hits selected: %d", len(hits))

    cands = load_candidate_csv(
        candidate_file,
        smiles_col=candidate_smiles_col,
        id_col=candidate_id_col,
        name_col=candidate_name_col,
        source_col=candidate_source_col,
    )
    candidate_fps = fingerprints_for_smiles(cands.df["canonical_smiles"].tolist())
    n_cand_fps = sum(1 for fp in candidate_fps if fp is not None)
    log.info("Fingerprinted %d / %d candidates", n_cand_fps, len(cands.df))

    hits_out = _build_hits_df_ic50(hits, compound_id_col=compound_id_col)

    analogues_out = _build_analogues_df(
        hits=hits,
        candidate_df=cands.df,
        candidate_fps=candidate_fps,
        compound_id_col=compound_id_col,
        top_analogues=top_analogues,
    )

    hits_path = output_dir / "hits.csv"
    analogues_path = output_dir / "analogues.csv"
    report_path = output_dir / "report.md"

    hits_out.to_csv(hits_path, index=False)
    analogues_out.to_csv(analogues_path, index=False)

    write_report(
        report_path,
        ReportInputs(
            screening_path=ic50_file,
            candidate_path=candidate_file,
            n_raw_screening_rows=screen.n_raw_rows,
            n_valid_screening_molecules=len(screen.df),
            n_unique_compounds=screen.n_unique_compounds,
            n_selected_hits=len(hits),
            n_candidate_molecules=len(cands.df),
            n_analogues_returned=len(analogues_out),
            selected_concentrations=[],
            activity_col=ic50_col,
            activity_direction="ascending",
            n_total_compounds=sel.n_total_compounds,
            n_eligible_compounds=sel.n_eligible_compounds,
            n_removed_single_conc=0,
            removed_single_conc_records=[],
            ic50_mode=True,
        ),
    )

    click.echo(f"Wrote {hits_path}")
    click.echo(f"Wrote {analogues_path}")
    click.echo(f"Wrote {report_path}")


if __name__ == "__main__":
    main()
