"""Search the EOS dataset for structural analogues of each top hit.

For each hit compound in hits.csv, computes Morgan-fingerprint Tanimoto
similarity against every compound in ic50_results.csv, returns the top N
most similar (excluding the hit itself), and annotates whether each EOS
analogue was also found as a ChEMBL neighbour for that hit.

Usage::

    python -m ecbd_hit_expander.eos_analogues \\
        --hits-file           reports/hits.csv \\
        --eos-file            ic50_results.csv \\
        --output              reports/eos_analogues.csv \\
        --chembl-file         reports/chembl_enrichment.csv
"""

from __future__ import annotations

import logging
from pathlib import Path

import click
import pandas as pd
from rdkit import Chem

from .similarity import fingerprints_for_smiles, top_k_analogues

log = logging.getLogger("ecbd_hit_expander.eos_analogues")

OUTPUT_COLS = [
    "hit_eos",
    "hit_ic50",
    "hit_canonical_smiles",
    "analogue_eos",
    "analogue_ic50",
    "analogue_smiles",
    "similarity",
    "in_chembl",
    "chembl_id",
    "chembl_pref_name",
]


def _canonical(smiles: str) -> str | None:
    if not smiles or not smiles.strip():
        return None
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        return None
    return Chem.MolToSmiles(mol)


def _build_chembl_lookup(
    chembl_df: pd.DataFrame,
) -> dict[str, dict[str, set[str]]]:
    """Return {hit_eos: {canonical_smiles: (chembl_id, pref_name)}} from enrichment CSV."""
    lookup: dict[str, dict[str, tuple[str, str]]] = {}
    if chembl_df is None or chembl_df.empty:
        return lookup
    for _, row in chembl_df.iterrows():
        hit_eos = str(row.get("hit_eos", "") or "")
        chem_smi = str(row.get("chembl_smiles", "") or "")
        chembl_id = str(row.get("chembl_id", "") or "")
        pref_name = str(row.get("pref_name", "") or "")
        if not hit_eos or not chem_smi or not chembl_id:
            continue
        canon = _canonical(chem_smi)
        if canon is None:
            continue
        if hit_eos not in lookup:
            lookup[hit_eos] = {}
        lookup[hit_eos][canon] = (chembl_id, pref_name)
    return lookup


def find_eos_analogues(
    hits_df: pd.DataFrame,
    eos_df: pd.DataFrame,
    *,
    hit_smiles_col: str = "canonical_smiles",
    hit_eos_col: str = "eos",
    hit_ic50_col: str | None = None,
    eos_smiles_col: str = "smiles",
    eos_id_col: str = "eos",
    eos_ic50_col: str = "IC50",
    top_n: int = 20,
    chembl_lookup: dict | None = None,
) -> pd.DataFrame:
    """Return a long-format DataFrame of EOS analogues for each hit."""

    # Canonicalise EOS library.
    eos_df = eos_df.copy()
    eos_df["_canon"] = eos_df[eos_smiles_col].apply(
        lambda s: _canonical(str(s)) if pd.notna(s) else None
    )
    eos_df = eos_df.loc[eos_df["_canon"].notna()].reset_index(drop=True)

    lib_smiles = eos_df["_canon"].tolist()
    lib_fps = fingerprints_for_smiles(lib_smiles)
    log.info("Fingerprinted %d / %d EOS library compounds", sum(f is not None for f in lib_fps), len(eos_df))

    # Detect IC50 column in hits_df.
    if hit_ic50_col is None:
        hit_ic50_col = "ic50" if "ic50" in hits_df.columns else None

    rows: list[dict] = []

    for _, hit in hits_df.iterrows():
        hit_eos = str(hit[hit_eos_col])
        hit_smiles_raw = str(hit.get(hit_smiles_col, "") or "")
        hit_canon = _canonical(hit_smiles_raw) or hit_smiles_raw
        hit_ic50 = hit.get(hit_ic50_col) if hit_ic50_col else float("nan")

        chembl_set: dict[str, tuple[str, str]] = (chembl_lookup or {}).get(hit_eos, {})

        scored = top_k_analogues(
            hit_smiles=hit_canon,
            candidate_smiles=lib_smiles,
            candidate_fps=lib_fps,
            top_k=top_n,
            exclude_exact_match=True,
        )

        if not scored:
            log.info("No EOS analogues found for %s", hit_eos)
            continue

        for cand_idx, sim in scored:
            cand_row = eos_df.iloc[cand_idx]
            analogue_eos = str(cand_row.get(eos_id_col, ""))
            # Skip if it's the same compound by EOS ID.
            if analogue_eos == hit_eos:
                continue
            analogue_smiles = cand_row["_canon"]
            try:
                analogue_ic50 = float(cand_row.get(eos_ic50_col, float("nan")))
            except (TypeError, ValueError):
                analogue_ic50 = float("nan")

            chembl_match = chembl_set.get(analogue_smiles)
            in_chembl = chembl_match is not None
            chembl_id = chembl_match[0] if chembl_match else ""
            chembl_pref = chembl_match[1] if chembl_match else ""

            rows.append({
                "hit_eos": hit_eos,
                "hit_ic50": hit_ic50,
                "hit_canonical_smiles": hit_canon,
                "analogue_eos": analogue_eos,
                "analogue_ic50": analogue_ic50,
                "analogue_smiles": analogue_smiles,
                "similarity": sim,
                "in_chembl": in_chembl,
                "chembl_id": chembl_id,
                "chembl_pref_name": chembl_pref,
            })

    if not rows:
        return pd.DataFrame(columns=OUTPUT_COLS)
    return pd.DataFrame(rows)[OUTPUT_COLS]


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option("--hits-file", default="reports/hits.csv", show_default=True,
              type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--eos-file", default="ic50_results.csv", show_default=True,
              type=click.Path(exists=True, dir_okay=False, path_type=Path),
              help="Full EOS dataset (ic50_results.csv).")
@click.option("--chembl-file", default=None,
              type=click.Path(dir_okay=False, path_type=Path),
              help="Optional chembl_enrichment.csv for ChEMBL annotation.")
@click.option("--output", default="reports/eos_analogues.csv", show_default=True,
              type=click.Path(path_type=Path))
@click.option("--top-n", default=20, show_default=True, type=int,
              help="Maximum EOS analogues per hit.")
@click.option("--smiles-col", default="canonical_smiles", show_default=True,
              help="SMILES column in hits.csv.")
@click.option("--verbose", is_flag=True, default=False)
def main(
    hits_file: Path,
    eos_file: Path,
    chembl_file: Path | None,
    output: Path,
    top_n: int,
    smiles_col: str,
    verbose: bool,
) -> None:
    """Find EOS dataset analogues for each hit compound."""
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(asctime)s %(levelname)s: %(message)s",
    )

    hits_df = pd.read_csv(hits_file)
    eos_df = pd.read_csv(eos_file)

    # Fall back to 'smiles' if canonical_smiles is absent.
    if smiles_col not in hits_df.columns and "smiles" in hits_df.columns:
        smiles_col = "smiles"

    chembl_lookup = None
    if chembl_file is not None and Path(chembl_file).exists():
        chembl_df = pd.read_csv(chembl_file)
        chembl_lookup = _build_chembl_lookup(chembl_df)
        log.info("Loaded ChEMBL lookup for %d hits", len(chembl_lookup))

    result = find_eos_analogues(
        hits_df,
        eos_df,
        hit_smiles_col=smiles_col,
        top_n=top_n,
        chembl_lookup=chembl_lookup,
    )

    output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output, index=False)
    n_in_chembl = int(result["in_chembl"].sum()) if not result.empty else 0
    click.echo("Wrote " + str(output) + " (" + str(len(result)) + " rows)")
    click.echo(
        str(result["hit_eos"].nunique() if not result.empty else 0) + " hits, "
        + str(n_in_chembl) + " analogues also in ChEMBL"
    )


if __name__ == "__main__":
    main()
