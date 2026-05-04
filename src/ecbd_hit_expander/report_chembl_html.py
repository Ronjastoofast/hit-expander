"""Generate a per-hit HTML ChEMBL enrichment report from chembl_enrichment.csv.

Usage::

    python -m ecbd_hit_expander.report_chembl_html \\
        --enrichment-file reports/chembl_enrichment.csv \\
        --hits-file       reports/hits.csv \\
        --output          reports/detailed_chembl_report.html
"""

from __future__ import annotations

import base64
import html as _html
from io import BytesIO
from pathlib import Path

import click
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw


# ---------------------------------------------------------------------------
# Rendering helpers  (shared with report_html.py pattern)
# ---------------------------------------------------------------------------

def _mol_png_b64(smiles: str, size: tuple[int, int]) -> str | None:
    if not smiles or not smiles.strip():
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    img = Draw.MolToImage(mol, size=size)
    buf = BytesIO()
    img.save(buf, format="PNG")
    return base64.b64encode(buf.getvalue()).decode("ascii")


def _img_tag(b64: str | None, size: tuple[int, int], alt: str = "") -> str:
    if b64 is None:
        return "<em style='color:#aaa'>no structure</em>"
    w, h = size
    return (
        '<img src="data:image/png;base64,' + b64 + '" '
        'width="' + str(w) + '" height="' + str(h) + '" '
        'alt="' + _html.escape(alt[:60]) + '">'
    )


def _esc(v: object) -> str:
    return _html.escape(str(v) if v is not None else "")


# ---------------------------------------------------------------------------
# CSS
# ---------------------------------------------------------------------------

_CSS = """
body {
    font-family: Arial, sans-serif;
    max-width: 1200px;
    margin: 2em auto;
    color: #222;
    font-size: 14px;
}
h1 { border-bottom: 2px solid #444; padding-bottom: 0.3em; }
h2 { color: #1a1a7a; margin-bottom: 0.2em; }
h3 { font-size: 1em; margin: 0.8em 0 0.3em; }
p.meta { margin: 0.2em 0; color: #555; font-size: 0.9em; }
.hit-section {
    border: 1px solid #ccc;
    border-radius: 6px;
    padding: 1.2em 1.5em;
    margin: 2em 0;
    background: #fafafa;
}
.hit-header { display: flex; align-items: flex-start; gap: 2em; flex-wrap: wrap; }
.hit-info { flex: 1; min-width: 180px; }
.no-match { color: #999; font-style: italic; margin-top: 0.5em; }
table {
    border-collapse: collapse;
    width: 100%;
    margin-top: 0.5em;
    background: #fff;
}
th {
    background: #e8e8f8;
    border: 1px solid #ccc;
    padding: 6px 10px;
    text-align: left;
}
td {
    border: 1px solid #ddd;
    padding: 6px 10px;
    vertical-align: middle;
}
td img { display: block; }
.sim { font-weight: bold; }
.targets { font-size: 0.82em; color: #444; max-width: 280px; }
.chembl-id { font-family: monospace; }
"""


# ---------------------------------------------------------------------------
# Report builder
# ---------------------------------------------------------------------------

def _eos_status_cell(row) -> str:
    status = str(row.get("eos_match_status", "") or "")
    if status == "MATCH":
        return "<strong style='color:#1a7a1a'>MATCH</strong>"
    if status == "NO MATCH":
        return "<span style='color:#999'>NO MATCH</span>"
    if status == "NO STRUCTURE":
        return "<span style='color:#ccc'>NO STRUCTURE</span>"
    return ""


def _fmt_ic50(val) -> str:
    try:
        f = float(val)
        if f != f:  # NaN
            return ""
        return "{:.4g}".format(f)
    except (TypeError, ValueError):
        return ""


def build_report(
    enrichment: pd.DataFrame,
    hits_meta: pd.DataFrame | None,
    enrichment_file: Path,
    img_size: tuple[int, int],
) -> str:
    """Return the full HTML string for the ChEMBL enrichment report."""
    # Build a fast lookup: eos -> (ic50, smiles) from hits_meta if available.
    meta: dict[str, dict] = {}
    if hits_meta is not None:
        smi_col = "canonical_smiles" if "canonical_smiles" in hits_meta.columns else "smiles"
        ic50_col = "ic50" if "ic50" in hits_meta.columns else None
        for _, row in hits_meta.iterrows():
            eos = str(row.get("eos", ""))
            meta[eos] = {
                "smiles": str(row.get(smi_col, "")),
                "ic50": row.get(ic50_col) if ic50_col else None,
            }

    n_hits = enrichment["hit_eos"].nunique()
    n_matched = enrichment[enrichment["chembl_id"] != ""]["hit_eos"].nunique()

    parts: list[str] = [
        "<!DOCTYPE html>",
        '<html lang="en">',
        "<head><meta charset='utf-8'>",
        "<title>ChEMBL Enrichment Report</title>",
        "<style>" + _CSS + "</style>",
        "</head><body>",
        "<h1>ECBD Hit Expander &mdash; ChEMBL Enrichment Report</h1>",
        '<p class="meta">Source: <code>' + _esc(enrichment_file) + "</code>"
        " &nbsp;|&nbsp; " + str(n_hits) + " hits queried"
        " &nbsp;|&nbsp; " + str(n_matched) + " matched ChEMBL compounds</p>",
        "<hr>",
    ]

    # Preserve hit rank order if available.
    if "hit_rank" in enrichment.columns:
        order = (
            enrichment.drop_duplicates("hit_eos")
            .sort_values("hit_rank")["hit_eos"]
            .tolist()
        )
    else:
        order = list(enrichment["hit_eos"].unique())

    for hit_eos in order:
        group = enrichment[enrichment["hit_eos"] == hit_eos].copy()
        has_matches = group["chembl_id"].ne("").any()

        # Hit SMILES: prefer hits_meta, fall back to hit_smiles in enrichment CSV.
        hit_smiles = ""
        hit_ic50 = None
        if hit_eos in meta:
            hit_smiles = meta[hit_eos].get("smiles", "")
            hit_ic50 = meta[hit_eos].get("ic50")
        if not hit_smiles and "hit_smiles" in group.columns:
            hit_smiles = str(group["hit_smiles"].iloc[0])

        hit_b64 = _mol_png_b64(hit_smiles, img_size)

        if hit_ic50 is not None:
            try:
                ic50_str = "{:.4g}".format(float(hit_ic50)) + " &micro;M"
            except (TypeError, ValueError):
                ic50_str = _esc(hit_ic50)
        else:
            ic50_str = "n/a"

        parts += [
            '<div class="hit-section">',
            "<h2>HIT: " + _esc(hit_eos) + "</h2>",
            '<div class="hit-header">',
            _img_tag(hit_b64, img_size, hit_smiles),
            '<div class="hit-info">',
            '<p class="meta"><strong>EOS ID:</strong> ' + _esc(hit_eos) + "</p>",
            '<p class="meta"><strong>IC50:</strong> ' + ic50_str + "</p>",
            '<p class="meta"><strong>ChEMBL matches:</strong> '
            + str(group[group["chembl_id"] != ""].shape[0]) + "</p>",
            "</div>",  # hit-info
            "</div>",  # hit-header
        ]

        if not has_matches:
            parts.append('<p class="no-match">No ChEMBL neighbours found at this similarity threshold.</p>')
        else:
            matched = group[group["chembl_id"] != ""].sort_values(
                "similarity", ascending=False
            )
            parts += [
                "<h3>ChEMBL neighbours (sorted by similarity)</h3>",
                "<table><thead><tr>"
                "<th>Structure</th>"
                "<th>ChEMBL ID</th>"
                "<th>Preferred name</th>"
                "<th>Similarity</th>"
                "<th>Activity count</th>"
                "<th>Assay count</th>"
                "<th>Known targets</th>"
                "<th>EOS match</th>"
                "<th>Matched EOS</th>"
                "<th>Matched IC50 (&micro;M)</th>"
                "</tr></thead><tbody>",
            ]
            for _, row in matched.iterrows():
                chem_smi = str(row.get("chembl_smiles", "") or "")
                chem_b64 = _mol_png_b64(chem_smi, img_size)
                sim = row["similarity"]
                try:
                    sim_str = "{:.4f}".format(float(sim))
                except (TypeError, ValueError):
                    sim_str = _esc(sim)
                targets = str(row.get("target_names", "") or "")
                target_html = "<br>".join(_esc(t.strip()) for t in targets.split(";") if t.strip())
                parts += [
                    "<tr>",
                    "<td>" + _img_tag(chem_b64, img_size, chem_smi) + "</td>",
                    '<td class="chembl-id">' + _esc(row.get("chembl_id", "")) + "</td>",
                    "<td>" + _esc(row.get("pref_name", "") or "") + "</td>",
                    '<td class="sim">' + sim_str + "</td>",
                    "<td>" + _esc(row.get("activity_count", "")) + "</td>",
                    "<td>" + _esc(row.get("assay_count", "")) + "</td>",
                    '<td class="targets">' + (target_html or "<em>none</em>") + "</td>",
                    "<td>" + _eos_status_cell(row) + "</td>",
                    "<td>" + _esc(row.get("matched_eos", "") or "") + "</td>",
                    "<td>" + _fmt_ic50(row.get("matched_ic50")) + "</td>",
                    "</tr>",
                ]
            parts.append("</tbody></table>")

        parts.append("</div>")  # hit-section

    parts += ["</body>", "</html>"]
    return "\n".join(parts)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option(
    "--enrichment-file",
    default="reports/chembl_enrichment.csv",
    show_default=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--hits-file",
    default=None,
    type=click.Path(exists=False, dir_okay=False, path_type=Path),
    help="Optional hits.csv for IC50 and canonical SMILES (improves hit images).",
)
@click.option(
    "--matches-file",
    default=None,
    type=click.Path(exists=False, dir_okay=False, path_type=Path),
    help="Optional chembl_eos_matches.csv (adds EOS match columns to the table).",
)
@click.option(
    "--output",
    default="reports/detailed_chembl_report.html",
    show_default=True,
    type=click.Path(path_type=Path),
)
@click.option("--img-width",  default=280, show_default=True, type=int)
@click.option("--img-height", default=180, show_default=True, type=int)
def main(
    enrichment_file: Path,
    matches_file: Path | None,
    hits_file: Path | None,
    output: Path,
    img_width: int,
    img_height: int,
) -> None:
    """Generate a per-hit HTML ChEMBL enrichment report with structure images."""
    enrichment = pd.read_csv(enrichment_file)
    if enrichment.empty:
        raise click.ClickException("chembl_enrichment.csv is empty.")

    # Merge EOS match columns if a matches file is provided.
    if matches_file is not None and Path(matches_file).exists():
        matches_df = pd.read_csv(matches_file)
        match_cols = [c for c in ("matched_eos", "matched_ic50", "eos_match_status") if c in matches_df.columns]
        if match_cols:
            merge_on = [c for c in ("hit_eos", "chembl_id") if c in matches_df.columns]
            enrichment = enrichment.merge(matches_df[merge_on + match_cols], on=merge_on, how="left")

    hits_meta: pd.DataFrame | None = None
    if hits_file is not None and Path(hits_file).exists():
        hits_meta = pd.read_csv(hits_file)

    img_size = (img_width, img_height)
    output.parent.mkdir(parents=True, exist_ok=True)
    html_content = build_report(enrichment, hits_meta, enrichment_file, img_size)
    output.write_text(html_content, encoding="utf-8")
    click.echo("Wrote " + str(output))
    click.echo(
        str(enrichment["hit_eos"].nunique()) + " hit sections, "
        + str(enrichment[enrichment["chembl_id"] != ""].shape[0]) + " ChEMBL neighbour rows."
    )


if __name__ == "__main__":
    main()
