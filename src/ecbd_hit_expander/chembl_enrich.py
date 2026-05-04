"""ChEMBL nearest-neighbour enrichment for hit compounds.

For each hit SMILES, queries the ChEMBL similarity API, retrieves matching
compound IDs, preferred names, known targets, and activity/assay counts, then
writes a tidy CSV.  Results are cached as JSON so repeated runs do not
re-query the API.

Usage::

    python -m ecbd_hit_expander.chembl_enrich \\
        --hits-file reports/hits.csv \\
        --output   reports/chembl_enrichment.csv
"""

from __future__ import annotations

import json
import logging
import time
from pathlib import Path

import click
import pandas as pd

log = logging.getLogger("ecbd_hit_expander.chembl_enrich")

# Output columns in the enrichment CSV.
ENRICHMENT_COLS = [
    "hit_eos",
    "hit_smiles",
    "chembl_id",
    "pref_name",
    "chembl_smiles",
    "similarity",
    "activity_count",
    "assay_count",
    "target_names",
]


# ---------------------------------------------------------------------------
# ChEMBL helpers
# ---------------------------------------------------------------------------

def _get_client():
    """Import and return the ChEMBL new_client lazily so the module can be
    imported even when chembl_webresource_client is not installed."""
    try:
        from chembl_webresource_client.new_client import new_client  # type: ignore
        return new_client
    except ImportError as e:
        raise ImportError(
            "chembl_webresource_client is required for ChEMBL enrichment. "
            "Install it with:  pip install chembl-webresource-client"
        ) from e


def _similarity_search(
    smiles: str,
    threshold: int,
    max_results: int,
    client,
) -> list[dict]:
    """Return up to *max_results* ChEMBL similarity hits for *smiles*."""
    try:
        results = (
            client.similarity
            .filter(smiles=smiles, similarity=threshold)
            .only(["molecule_chembl_id", "similarity", "pref_name", "molecule_structures"])
        )
        out = []
        for r in results:
            structs = r.get("molecule_structures") or {}
            out.append({
                "chembl_id": r.get("molecule_chembl_id", ""),
                "pref_name": r.get("pref_name") or "",
                "chembl_smiles": structs.get("canonical_smiles") or "",
                "similarity": float(r.get("similarity", 0.0)),
            })
            if len(out) >= max_results:
                break
        return out
    except Exception as exc:
        log.warning("Similarity search failed for SMILES %.40s: %s", smiles, exc)
        return []


def _fetch_activity_summary(chembl_id: str, client) -> dict:
    """Return activity_count, assay_count, and target_names for *chembl_id*."""
    try:
        acts = (
            client.activity
            .filter(molecule_chembl_id=chembl_id)
            .only(["assay_chembl_id", "target_pref_name", "standard_type"])
        )
        assay_ids: set[str] = set()
        target_names: set[str] = set()
        activity_count = 0
        for a in acts:
            activity_count += 1
            assay_id = a.get("assay_chembl_id") or ""
            if assay_id:
                assay_ids.add(assay_id)
            tn = a.get("target_pref_name") or ""
            if tn:
                target_names.add(tn)
        return {
            "activity_count": activity_count,
            "assay_count": len(assay_ids),
            "target_names": "; ".join(sorted(target_names)),
        }
    except Exception as exc:
        log.warning("Activity fetch failed for %s: %s", chembl_id, exc)
        return {"activity_count": 0, "assay_count": 0, "target_names": ""}


# ---------------------------------------------------------------------------
# Cache helpers
# ---------------------------------------------------------------------------

def _cache_path(cache_dir: Path, hit_eos: str, threshold: int, max_results: int) -> Path:
    safe = str(hit_eos).replace("/", "_").replace("\\", "_")
    return cache_dir / (safe + "_t" + str(threshold) + "_n" + str(max_results) + ".json")


def _load_cache(path: Path) -> list[dict] | None:
    if path.exists():
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            return None
    return None


def _save_cache(path: Path, data: list[dict]) -> None:
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(data, indent=2), encoding="utf-8")
    except Exception as exc:
        log.debug("Cache write failed: %s", exc)


# ---------------------------------------------------------------------------
# Core enrichment logic
# ---------------------------------------------------------------------------

def enrich_hits(
    hits_df: pd.DataFrame,
    *,
    smiles_col: str = "canonical_smiles",
    eos_col: str = "eos",
    threshold: int = 70,
    max_per_hit: int = 5,
    cache_dir: Path | None = None,
    delay_s: float = 0.3,
) -> pd.DataFrame:
    """Query ChEMBL for each row in *hits_df* and return an enrichment frame.

    Parameters
    ----------
    hits_df:
        DataFrame with at least *eos_col* and *smiles_col* columns.
    threshold:
        Tanimoto similarity threshold for the ChEMBL search (0-100).
    max_per_hit:
        Maximum number of ChEMBL matches to retrieve per hit.
    cache_dir:
        Directory for per-hit JSON cache files.  Pass ``None`` to disable.
    delay_s:
        Seconds to sleep between API calls to be polite to the ChEMBL servers.
    """
    client = _get_client()
    rows: list[dict] = []

    for _, hit in hits_df.iterrows():
        eos = str(hit[eos_col])
        smiles = str(hit[smiles_col])

        # --- similarity search (cached) ---
        cached = None
        cache_file: Path | None = None
        if cache_dir is not None:
            cache_file = _cache_path(cache_dir, eos, threshold, max_per_hit)
            cached = _load_cache(cache_file)

        if cached is not None:
            log.debug("Cache hit for %s", eos)
            sim_hits = cached
        else:
            log.info("Querying ChEMBL similarity for %s ...", eos)
            sim_hits = _similarity_search(smiles, threshold, max_per_hit, client)
            if not sim_hits:
                log.info("  No ChEMBL matches for %s (threshold=%d%%)", eos, threshold)
            if cache_file is not None:
                _save_cache(cache_file, sim_hits)
            time.sleep(delay_s)

        if not sim_hits:
            # Record a no-match row so every hit appears in the output.
            rows.append({
                "hit_eos": eos,
                "hit_smiles": smiles,
                "chembl_id": "",
                "pref_name": "",
                "chembl_smiles": "",
                "similarity": float("nan"),
                "activity_count": 0,
                "assay_count": 0,
                "target_names": "",
            })
            continue

        for match in sim_hits:
            chembl_id = match["chembl_id"]
            log.info("  %s -> %s (sim=%.1f)", eos, chembl_id, match["similarity"])
            acts = _fetch_activity_summary(chembl_id, client)
            time.sleep(delay_s)
            rows.append({
                "hit_eos": eos,
                "hit_smiles": smiles,
                "chembl_id": chembl_id,
                "pref_name": match["pref_name"],
                "chembl_smiles": match.get("chembl_smiles", ""),
                "similarity": match["similarity"],
                **acts,
            })

    if not rows:
        return pd.DataFrame(columns=ENRICHMENT_COLS)
    return pd.DataFrame(rows)[ENRICHMENT_COLS]


# ---------------------------------------------------------------------------
# Summary for report.md
# ---------------------------------------------------------------------------

def chembl_summary_lines(df: pd.DataFrame) -> list[str]:
    """Return a short list of Markdown lines summarising the enrichment."""
    matched = df[df["chembl_id"] != ""]
    n_hits = df["hit_eos"].nunique()
    n_matched = matched["hit_eos"].nunique()

    lines = [
        "## ChEMBL Enrichment\n",
        "- Hits queried: **" + str(n_hits) + "**",
        "- Hits with at least one ChEMBL match: **" + str(n_matched) + "**",
    ]

    if not matched.empty:
        # Collect all targets, flatten the semicolon-separated lists.
        all_targets: list[str] = []
        for t in matched["target_names"].dropna():
            all_targets.extend([x.strip() for x in str(t).split(";") if x.strip()])
        from collections import Counter
        top = Counter(all_targets).most_common(5)
        if top:
            lines.append("- Most common targets (up to 5):")
            for name, cnt in top:
                lines.append("  - " + name + " (" + str(cnt) + " hit(s))")
    lines.append("")
    return lines


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option(
    "--hits-file",
    default="reports/hits.csv",
    show_default=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="hits.csv produced by the hit-expander pipeline.",
)
@click.option(
    "--smiles-col",
    default="canonical_smiles",
    show_default=True,
    help="SMILES column name in hits.csv.",
)
@click.option(
    "--eos-col",
    default="eos",
    show_default=True,
    help="Compound-ID column name in hits.csv.",
)
@click.option(
    "--output",
    default="reports/chembl_enrichment.csv",
    show_default=True,
    type=click.Path(path_type=Path),
)
@click.option(
    "--threshold",
    default=70,
    show_default=True,
    type=click.IntRange(1, 100),
    help="Tanimoto similarity threshold for ChEMBL search (percent).",
)
@click.option(
    "--max-per-hit",
    default=5,
    show_default=True,
    type=int,
    help="Maximum ChEMBL matches to retrieve per hit.",
)
@click.option(
    "--cache-dir",
    default="reports/.chembl_cache",
    show_default=True,
    type=click.Path(path_type=Path),
    help="Directory for per-hit JSON cache.  Pass empty string to disable.",
)
@click.option(
    "--no-cache",
    is_flag=True,
    default=False,
    help="Disable local cache (always re-query ChEMBL).",
)
@click.option(
    "--append-to-report",
    default=None,
    type=click.Path(path_type=Path),
    help="Optional report.md path; appends a ChEMBL summary section.",
)
@click.option("--verbose", is_flag=True, default=False)
def main(
    hits_file: Path,
    smiles_col: str,
    eos_col: str,
    output: Path,
    threshold: int,
    max_per_hit: int,
    cache_dir: Path,
    no_cache: bool,
    append_to_report: Path | None,
    verbose: bool,
) -> None:
    """Query ChEMBL for nearest neighbours of each hit and write enrichment CSV."""
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(level=level, format="%(asctime)s %(levelname)s: %(message)s")

    hits_df = pd.read_csv(hits_file)
    if hits_df.empty:
        raise click.ClickException("hits.csv is empty.")

    # Fall back to 'smiles' if canonical_smiles column is absent.
    if smiles_col not in hits_df.columns and "smiles" in hits_df.columns:
        smiles_col = "smiles"
    if smiles_col not in hits_df.columns:
        raise click.ClickException(
            "SMILES column '" + smiles_col + "' not found in " + str(hits_file) +
            ". Found: " + str(list(hits_df.columns))
        )

    effective_cache = None if no_cache else cache_dir
    output.parent.mkdir(parents=True, exist_ok=True)

    enrichment = enrich_hits(
        hits_df,
        smiles_col=smiles_col,
        eos_col=eos_col,
        threshold=threshold,
        max_per_hit=max_per_hit,
        cache_dir=effective_cache,
    )

    enrichment.to_csv(output, index=False)
    click.echo("Wrote " + str(output) + " (" + str(len(enrichment)) + " rows)")

    matched = int((enrichment["chembl_id"] != "").sum())
    click.echo(
        str(enrichment["hit_eos"].nunique()) + " hits queried, "
        + str(enrichment[enrichment["chembl_id"] != ""]["hit_eos"].nunique()) + " matched ChEMBL compounds"
    )

    if append_to_report is not None and append_to_report.exists():
        summary = chembl_summary_lines(enrichment)
        existing = append_to_report.read_text(encoding="utf-8")
        append_to_report.write_text(
            existing.rstrip() + "\n\n" + "\n".join(summary),
            encoding="utf-8",
        )
        click.echo("Appended ChEMBL summary to " + str(append_to_report))


if __name__ == "__main__":
    main()
