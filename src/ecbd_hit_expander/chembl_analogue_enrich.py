"""Annotate analogues.csv with ChEMBL nearest-neighbour data.

For each unique analogue SMILES in analogues.csv, queries ChEMBL similarity
search (threshold configurable, default 90%) and retrieves the best match.
Adds six columns to analogues.csv in-place (or to a separate output):

    chembl_match          bool  — True if a ChEMBL match was found
    chembl_id             str   — e.g. CHEMBL12345
    chembl_pref_name      str   — preferred name
    chembl_targets        str   — semicolon-separated target names
    chembl_activity_count int
    chembl_assay_count    int

Results are cached by canonical SMILES so the API is only called once per
unique structure across runs.

Usage::

    ecbd-hit-expander-analogue-chembl \\
        --analogues-file reports/analogues.csv \\
        --output         reports/analogues.csv \\
        --threshold      90
"""

from __future__ import annotations

import hashlib
import json
import logging
import time
from pathlib import Path

import click
import pandas as pd

from .chembl_enrich import _fetch_activity_summary, _get_client, _similarity_search

log = logging.getLogger("ecbd_hit_expander.chembl_analogue_enrich")

CHEMBL_COLS = [
    "chembl_match",
    "chembl_id",
    "chembl_pref_name",
    "chembl_targets",
    "chembl_activity_count",
    "chembl_assay_count",
]

_EMPTY_MATCH = {
    "chembl_match": False,
    "chembl_id": "",
    "chembl_pref_name": "",
    "chembl_targets": "",
    "chembl_activity_count": 0,
    "chembl_assay_count": 0,
}


def _smiles_cache_path(cache_dir: Path, smiles: str, threshold: int) -> Path:
    key = hashlib.sha256((smiles + "|" + str(threshold)).encode()).hexdigest()[:16]
    return cache_dir / ("ana_" + key + ".json")


def _load_cache(path: Path) -> dict | None:
    if path.exists():
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            return None
    return None


def _save_cache(path: Path, data: dict) -> None:
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(data, indent=2), encoding="utf-8")
    except Exception as exc:
        log.debug("Cache write failed: %s", exc)


def _query_one(smiles: str, threshold: int, client) -> dict:
    """Query ChEMBL for a single SMILES; return best match or empty dict."""
    hits = _similarity_search(smiles, threshold, max_results=1, client=client)
    if not hits:
        return dict(_EMPTY_MATCH)
    best = hits[0]
    chembl_id = best["chembl_id"]
    acts = _fetch_activity_summary(chembl_id, client)
    return {
        "chembl_match": True,
        "chembl_id": chembl_id,
        "chembl_pref_name": best.get("pref_name", ""),
        "chembl_targets": acts["target_names"],
        "chembl_activity_count": acts["activity_count"],
        "chembl_assay_count": acts["assay_count"],
    }


def enrich_analogues(
    df: pd.DataFrame,
    *,
    smiles_col: str = "candidate_canonical_smiles",
    threshold: int = 90,
    cache_dir: Path | None = None,
    delay_s: float = 0.3,
) -> pd.DataFrame:
    """Return *df* with ChEMBL annotation columns appended.

    Deduplicates by analogue SMILES so each unique structure is queried once.
    """
    # Fall back column name.
    if smiles_col not in df.columns:
        for alt in ("candidate_smiles", "canonical_smiles", "smiles"):
            if alt in df.columns:
                smiles_col = alt
                break

    client = _get_client()

    unique_smiles = df[smiles_col].dropna().unique().tolist()
    log.info("Querying ChEMBL for %d unique analogue structures (threshold=%d%%)...",
             len(unique_smiles), threshold)

    lookup: dict[str, dict] = {}

    for smi in unique_smiles:
        smi = str(smi).strip()
        if not smi:
            lookup[smi] = dict(_EMPTY_MATCH)
            continue

        cache_file = None
        cached = None
        if cache_dir is not None:
            cache_file = _smiles_cache_path(cache_dir, smi, threshold)
            cached = _load_cache(cache_file)

        if cached is not None:
            log.debug("Cache hit for %.40s", smi)
            lookup[smi] = cached
        else:
            log.info("  Querying: %.60s ...", smi)
            result = _query_one(smi, threshold, client)
            lookup[smi] = result
            if cache_file is not None:
                _save_cache(cache_file, result)
            time.sleep(delay_s)

    # Map results back onto all rows.
    for col in CHEMBL_COLS:
        df[col] = df[smiles_col].map(lambda s: lookup.get(str(s).strip(), _EMPTY_MATCH)[col])

    n_matched = int(df["chembl_match"].sum())
    log.info("Done: %d / %d analogue rows matched ChEMBL.", n_matched, len(df))
    return df


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option("--analogues-file", default="reports/analogues.csv", show_default=True,
              type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--output", default="reports/analogues.csv", show_default=True,
              type=click.Path(path_type=Path),
              help="Output path (defaults to overwriting analogues.csv).")
@click.option("--smiles-col", default="candidate_canonical_smiles", show_default=True)
@click.option("--threshold", default=90, show_default=True, type=click.IntRange(1, 100),
              help="ChEMBL similarity threshold (percent).")
@click.option("--cache-dir", default="reports/.chembl_analogue_cache", show_default=True,
              type=click.Path(path_type=Path))
@click.option("--no-cache", is_flag=True, default=False)
@click.option("--verbose", is_flag=True, default=False)
def main(
    analogues_file: Path,
    output: Path,
    smiles_col: str,
    threshold: int,
    cache_dir: Path,
    no_cache: bool,
    verbose: bool,
) -> None:
    """Annotate analogues.csv with ChEMBL nearest-neighbour data."""
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(asctime)s %(levelname)s: %(message)s",
    )

    df = pd.read_csv(analogues_file)
    if df.empty:
        raise click.ClickException("analogues.csv is empty.")

    effective_cache = None if no_cache else cache_dir

    df = enrich_analogues(
        df,
        smiles_col=smiles_col,
        threshold=threshold,
        cache_dir=effective_cache,
    )

    output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output, index=False)
    n_matched = int(df["chembl_match"].sum())
    click.echo("Wrote " + str(output) + " (" + str(len(df)) + " rows)")
    click.echo(str(n_matched) + " / " + str(len(df)) + " analogue rows matched ChEMBL")


if __name__ == "__main__":
    main()
