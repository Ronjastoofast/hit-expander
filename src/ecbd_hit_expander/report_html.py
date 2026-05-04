"""Generate a human-readable per-hit HTML analogue report from analogues.csv.

Usage::

    python -m ecbd_hit_expander.report_html \\
        --analogues-file reports/analogues.csv \\
        --output reports/detailed_analogue_report.html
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
# Molecule rendering helpers
# ---------------------------------------------------------------------------

def _mol_to_png_b64(smiles: str, size: tuple[int, int]) -> str | None:
    """Return a base64-encoded PNG for *smiles*, or None if unparseable."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    img = Draw.MolToImage(mol, size=size)
    buf = BytesIO()
    img.save(buf, format="PNG")
    return base64.b64encode(buf.getvalue()).decode("ascii")


def _img_tag(b64: str | None, alt: str = "", size: tuple[int, int] = (300, 200)) -> str:
    if b64 is None:
        return "<em style='color:#999'>unparseable</em>"
    w, h = size
    return (
        '<img src="data:image/png;base64,' + b64 + '" '
        'width="' + str(w) + '" height="' + str(h) + '" '
        'alt="' + _html.escape(alt[:60]) + '" />'
    )


# ---------------------------------------------------------------------------
# CSS
# ---------------------------------------------------------------------------

_CSS = """
body {
    font-family: Arial, sans-serif;
    max-width: 1400px;
    margin: 2em auto;
    color: #222;
    font-size: 14px;
}
h1 { border-bottom: 2px solid #444; padding-bottom: 0.3em; }
h2 { margin-bottom: 0.3em; color: #1a1a7a; }
h3 { margin: 0.8em 0 0.3em; font-size: 1em; }
.meta { color: #555; font-size: 0.9em; margin: 0.2em 0; }
.hit-section {
    border: 1px solid #ccc;
    border-radius: 6px;
    padding: 1.2em 1.5em;
    margin: 2em 0;
    background: #fafafa;
}
.hit-header { display: flex; align-items: flex-start; gap: 2em; flex-wrap: wrap; }
.hit-info { flex: 1; min-width: 200px; }
.smiles {
    font-family: monospace;
    font-size: 0.78em;
    word-break: break-all;
    max-width: 400px;
    color: #444;
}
table {
    border-collapse: collapse;
    width: 100%;
    margin-top: 0.5em;
    background: #fff;
}
th {
    background: #eef;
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
.badge-match {
    display: inline-block;
    background: #d4edda;
    color: #155724;
    border-radius: 4px;
    padding: 2px 7px;
    font-size: 0.85em;
    font-weight: bold;
}
.badge-nomatch {
    display: inline-block;
    background: #f0f0f0;
    color: #888;
    border-radius: 4px;
    padding: 2px 7px;
    font-size: 0.85em;
}
.chembl-id a { color: #1a1a7a; text-decoration: none; font-weight: bold; }
.chembl-id a:hover { text-decoration: underline; }
.targets { font-size: 0.82em; color: #444; max-width: 220px; }
"""


# ---------------------------------------------------------------------------
# HTML builder
# ---------------------------------------------------------------------------

def _esc(v: object) -> str:
    return _html.escape(str(v))


_CHEMBL_COLS = {
    "chembl_match", "chembl_id", "chembl_pref_name",
    "chembl_targets", "chembl_activity_count", "chembl_assay_count",
}


def _chembl_cell(row: pd.Series) -> str:
    """Render the ChEMBL annotation cell for one analogue row."""
    match = row.get("chembl_match", False)
    # pandas may read bool as bool or as string "True"/"False"
    if str(match).lower() not in ("true", "1", "yes"):
        return '<span class="badge-nomatch">NO CHEMBL MATCH</span>'
    chembl_id = _esc(str(row.get("chembl_id", "") or ""))
    pref = _esc(str(row.get("chembl_pref_name", "") or ""))
    targets = _esc(str(row.get("chembl_targets", "") or ""))
    act = str(row.get("chembl_activity_count", ""))
    assay = str(row.get("chembl_assay_count", ""))
    url = "https://www.ebi.ac.uk/chembl/compound_report_card/" + chembl_id + "/"
    parts = ['<span class="badge-match">ChEMBL</span> ']
    parts.append('<span class="chembl-id"><a href="' + url + '" target="_blank">' + chembl_id + '</a></span>')
    if pref:
        parts.append('<br><em>' + pref + '</em>')
    if act or assay:
        parts.append('<br><small>Act: ' + act + ' | Assays: ' + assay + '</small>')
    if targets:
        parts.append('<br><span class="targets">' + targets + '</span>')
    return "".join(parts)


def build_report(
    df: pd.DataFrame,
    analogues_file: Path,
    img_size: tuple[int, int],
) -> str:
    """Return the full HTML string for the analogue report."""
    # Normalise column names to handle either naming convention.
    hit_smi_col = "hit_canonical_smiles" if "hit_canonical_smiles" in df.columns else "hit_smiles"
    cand_smi_col = (
        "candidate_canonical_smiles" if "candidate_canonical_smiles" in df.columns else "candidate_smiles"
    )

    # Detect whether ChEMBL annotation columns are present.
    has_chembl = _CHEMBL_COLS.issubset(set(df.columns))

    n_hits = df["hit_eos"].nunique()
    n_rows = len(df)

    parts: list[str] = [
        '<!DOCTYPE html>',
        '<html lang="en">',
        '<head><meta charset="utf-8">',
        '<title>Analogue Report</title>',
        '<style>' + _CSS + '</style>',
        '</head><body>',
        '<h1>ECBD Hit Expander &mdash; Analogue Report</h1>',
        '<p class="meta">Source: <code>' + _esc(analogues_file) + '</code>'
        ' &nbsp;|&nbsp; ' + str(n_rows) + ' analogue rows'
        ' &nbsp;|&nbsp; ' + str(n_hits) + ' hit compounds'
        + (' &nbsp;|&nbsp; <strong>ChEMBL annotations included</strong>' if has_chembl else '')
        + '</p>',
        '<hr>',
    ]

    # Group by hit_eos; preserve the rank order if hit_rank is present.
    if "hit_rank" in df.columns:
        order = df.drop_duplicates("hit_eos").sort_values("hit_rank")["hit_eos"].tolist()
    else:
        order = df["hit_eos"].unique().tolist()

    for hit_eos in order:
        group = df[df["hit_eos"] == hit_eos].sort_values(
            "tanimoto_similarity", ascending=False
        )
        first = group.iloc[0]
        hit_smiles = str(first[hit_smi_col])
        hit_ic50 = first.get("hit_activity", float("nan"))

        hit_b64 = _mol_to_png_b64(hit_smiles, img_size)

        try:
            ic50_str = "{:.4g}".format(float(hit_ic50)) + " &micro;M"
        except (TypeError, ValueError):
            ic50_str = _esc(hit_ic50)

        n_chembl = int(group["chembl_match"].astype(str).str.lower().isin(["true","1","yes"]).sum()) if has_chembl else 0

        parts += [
            '<div class="hit-section">',
            '<h2>HIT: ' + _esc(hit_eos) + '</h2>',
            '<div class="hit-header">',
            _img_tag(hit_b64, hit_smiles, img_size),
            '<div class="hit-info">',
            '<p class="meta"><strong>EOS ID:</strong> ' + _esc(hit_eos) + '</p>',
            '<p class="meta"><strong>IC50:</strong> ' + ic50_str + '</p>',
            '<p class="meta"><strong>SMILES:</strong></p>',
            '<p class="smiles">' + _esc(hit_smiles) + '</p>',
            '<p class="meta"><strong>Analogues:</strong> ' + str(len(group)) + '</p>',
        ]
        if has_chembl:
            parts.append('<p class="meta"><strong>ChEMBL matches:</strong> ' + str(n_chembl) + '</p>')
        parts += [
            '</div>',  # hit-info
            '</div>',  # hit-header
        ]
        parts.append('<h3>Top analogues (sorted by Tanimoto similarity)</h3>')
        thead = (
            '<table><thead><tr>'
            '<th>Structure</th>'
            '<th>Candidate ID</th>'
            '<th>Tanimoto</th>'
            '<th>SMILES</th>'
        )
        if has_chembl:
            thead += '<th>ChEMBL</th>'
        thead += '</tr></thead><tbody>'
        parts.append(thead)

        for _, row in group.iterrows():
            cand_smiles = str(row[cand_smi_col])
            cand_b64 = _mol_to_png_b64(cand_smiles, img_size)
            cand_id = row.get("candidate_id", "")
            sim = row["tanimoto_similarity"]
            cells = [
                '<tr>',
                '<td>' + _img_tag(cand_b64, cand_smiles, img_size) + '</td>',
                '<td>' + _esc(cand_id) + '</td>',
                '<td class="sim">' + "{:.4f}".format(float(sim)) + '</td>',
                '<td class="smiles">' + _esc(cand_smiles) + '</td>',
            ]
            if has_chembl:
                cells.append('<td>' + _chembl_cell(row) + '</td>')
            cells.append('</tr>')
            parts += cells

        parts += ['</tbody></table>', '</div>']  # table, hit-section

    parts += ['</body>', '</html>']
    return "\n".join(parts)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option(
    "--analogues-file",
    default="reports/analogues.csv",
    show_default=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="Path to analogues.csv produced by the hit-expander pipeline.",
)
@click.option(
    "--output",
    default="reports/detailed_analogue_report.html",
    show_default=True,
    type=click.Path(path_type=Path),
    help="Output HTML file path.",
)
@click.option("--img-width", default=300, show_default=True, type=int)
@click.option("--img-height", default=200, show_default=True, type=int)
def main(
    analogues_file: Path,
    output: Path,
    img_width: int,
    img_height: int,
) -> None:
    """Generate a per-hit HTML analogue report with rendered molecule images."""
    df = pd.read_csv(analogues_file)
    if df.empty:
        raise click.ClickException("analogues.csv is empty — nothing to report.")

    img_size = (img_width, img_height)
    output.parent.mkdir(parents=True, exist_ok=True)
    html_content = build_report(df, analogues_file, img_size)
    output.write_text(html_content, encoding="utf-8")
    click.echo("Wrote " + str(output))
    click.echo(
        str(df["hit_eos"].nunique()) + " hit sections, "
        + str(len(df)) + " analogue rows."
    )


if __name__ == "__main__":
    main()
