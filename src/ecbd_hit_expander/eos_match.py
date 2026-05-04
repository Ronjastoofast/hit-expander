"""Exact canonical-SMILES cross-reference between ChEMBL neighbours and EOS dataset.

For each ChEMBL neighbour in chembl_enrichment.csv, canonicalise chembl_smiles
via RDKit and look it up in a pre-built dict of canonicalised EOS SMILES.
Writes chembl_eos_matches.csv with three extra columns:
  matched_eos, matched_ic50, eos_match_status  (MATCH | NO MATCH | NO STRUCTURE)

Usage::

    python -m ecbd_hit_expander.eos_match
        --eos-file           ic50_results.csv
        --enrichment-file    reports/chembl_enrichment.csv
        --output             reports/chembl_eos_matches.csv
"""

from __future__ import annotations

import logging
from pathlib import Path

import click
import pandas as pd
from rdkit import Chem

log = logging.getLogger("ecbd_hit_expander.eos_match")


def _canonical(smiles: str) -> str | None:
    """Return RDKit canonical SMILES, or None if unparseable."""
    if not smiles or not smiles.strip():
        return None
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        return None
    return Chem.MolToSmiles(mol)


def build_eos_lookup(
    eos_df: pd.DataFrame,
    smiles_col: str = "smiles",
    eos_col: str = "eos",
    ic50_col: str = "IC50",
) -> dict[str, tuple[str, float | None]]:
    """Return {canonical_smiles: (eos_id, ic50)} for all parseable EOS rows."""
    lookup: dict[str, tuple[str, float | None]] = {}
    for _, row in eos_df.iterrows():
        canon = _canonical(str(row.get(smiles_col, "") or ""))
        if canon is None:
            continue
        eos = str(row.get(eos_col, ""))
        try:
            ic50 = float(row.get(ic50_col, float("nan")))
        except (TypeError, ValueError):
            ic50 = None
        if canon not in lookup:
            lookup[canon] = (eos, ic50)
    return lookup


def match_enrichment(
    enrichment: pd.DataFrame,
    lookup: dict[str, tuple[str, float | None]],
    chembl_smiles_col: str = "chembl_smiles",
) -> pd.DataFrame:
    """Add matched_eos, matched_ic50, eos_match_status columns to enrichment."""
    matched_eos_list: list[str] = []
    matched_ic50_list: list[object] = []
    status_list: list[str] = []

    for _, row in enrichment.iterrows():
        raw = str(row.get(chembl_smiles_col, "") or "")
        if not raw.strip() or str(row.get("chembl_id", "")) == "":
            # No ChEMBL match row — nothing to cross-reference.
            matched_eos_list.append("")
            matched_ic50_list.append(float("nan"))
            status_list.append("NO STRUCTURE")
            continue

        canon = _canonical(raw)
        if canon is None:
            matched_eos_list.append("")
            matched_ic50_list.append(float("nan"))
            status_list.append("NO STRUCTURE")
            continue

        if canon in lookup:
            eos_id, ic50 = lookup[canon]
            matched_eos_list.append(eos_id)
            matched_ic50_list.append(ic50 if ic50 is not None else float("nan"))
            status_list.append("MATCH")
        else:
            matched_eos_list.append("")
            matched_ic50_list.append(float("nan"))
            status_list.append("NO MATCH")

    out = enrichment.copy()
    out["matched_eos"] = matched_eos_list
    out["matched_ic50"] = matched_ic50_list
    out["eos_match_status"] = status_list
    return out


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option("--eos-file", default="ic50_results.csv", show_default=True,
              type=click.Path(exists=True, dir_okay=False, path_type=Path),
              help="EOS dataset CSV (columns: eos, smiles, IC50).")
@click.option("--enrichment-file", default="reports/chembl_enrichment.csv", show_default=True,
              type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--output", default="reports/chembl_eos_matches.csv", show_default=True,
              type=click.Path(path_type=Path))
@click.option("--smiles-col", default="smiles", show_default=True)
@click.option("--eos-col", default="eos", show_default=True)
@click.option("--ic50-col", default="IC50", show_default=True)
@click.option("--verbose", is_flag=True, default=False)
def main(
    eos_file: Path,
    enrichment_file: Path,
    output: Path,
    smiles_col: str,
    eos_col: str,
    ic50_col: str,
    verbose: bool,
) -> None:
    """Cross-reference ChEMBL neighbours against the EOS dataset by exact canonical SMILES."""
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(asctime)s %(levelname)s: %(message)s",
    )

    eos_df = pd.read_csv(eos_file)
    lookup = build_eos_lookup(eos_df, smiles_col=smiles_col, eos_col=eos_col, ic50_col=ic50_col)
    log.info("EOS lookup built: %d unique canonical SMILES from %d rows", len(lookup), len(eos_df))

    enrichment = pd.read_csv(enrichment_file)
    result = match_enrichment(enrichment, lookup)

    n_match = int((result["eos_match_status"] == "MATCH").sum())
    n_no_match = int((result["eos_match_status"] == "NO MATCH").sum())
    n_no_struct = int((result["eos_match_status"] == "NO STRUCTURE").sum())
    log.info("Results: %d MATCH, %d NO MATCH, %d NO STRUCTURE", n_match, n_no_match, n_no_struct)

    output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output, index=False)
    click.echo("Wrote " + str(output) + " (" + str(len(result)) + " rows)")
    click.echo("MATCH: " + str(n_match) + "  NO MATCH: " + str(n_no_match) + "  NO STRUCTURE: " + str(n_no_struct))


if __name__ == "__main__":
    main()
