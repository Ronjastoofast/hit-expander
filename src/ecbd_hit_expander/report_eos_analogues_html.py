"""HTML report for EOS analogue discovery results.

Reads reports/eos_analogues.csv and generates a styled HTML page showing,
for each hit: its structure, EOS ID, IC50, and a table of structural
analogues found in the EOS dataset with their IC50, Tanimoto similarity,
and ChEMBL annotation.

Usage::

    ecbd-hit-expander-eos-analogues-html \\
        --analogues-file reports/eos_analogues.csv \\
        --output         reports/eos_analogues_report.html
"""

from __future__ import annotations

import base64
import io
import logging
import math
from pathlib import Path

import click
import pandas as pd

log = logging.getLogger("ecbd_hit_expander.report_eos_analogues_html")

try:
    from rdkit import Chem
    from rdkit.Chem.Draw import MolToImage
    _HAVE_RDKIT = True
except ImportError:
    _HAVE_RDKIT = False


def _mol_to_png_b64(smiles: str, size: tuple[int, int]) -> str | None:
    if not _HAVE_RDKIT or not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    img = MolToImage(mol, size=size)
    buf = io.BytesIO()
    img.save(buf, format="PNG")
    return base64.b64encode(buf.getvalue()).decode()


def _img_tag(b64: str | None, alt: str, size: tuple[int, int]) -> str:
    if b64 is None:
        return '<span class="no-img">No structure</span>'
    w, h = size
    return (
        '<img src="data:image/png;base64,' + b64 + '" '
        'alt="' + alt + '" width="' + str(w) + '" height="' + str(h) + '">'
    )


def _fmt(val, ndigits: int = 4) -> str:
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return ""
    try:
        f = float(val)
        if math.isnan(f):
            return ""
        return "{:.{}g}".format(f, ndigits)
    except (TypeError, ValueError):
        return str(val)


def _chembl_cell(row: pd.Series) -> str:
    in_chembl = row.get("in_chembl", False)
    chembl_id = str(row.get("chembl_id", "") or "")
    pref = str(row.get("chembl_pref_name", "") or "")
    if in_chembl and chembl_id:
        url = "https://www.ebi.ac.uk/chembl/compound_report_card/" + chembl_id + "/"
        label = chembl_id + (" — " + pref if pref else "")
        return (
            '<span class="badge badge-green">In ChEMBL</span><br>'
            '<a href="' + url + '" target="_blank">' + label + "</a>"
        )
    return '<span class="badge badge-grey">Not in ChEMBL</span>'


def build_report(
    df: pd.DataFrame,
    analogues_file: Path,
    img_size: tuple[int, int],
) -> str:
    hit_img_size = (img_size[0], img_size[1])
    tbl_img_size = (img_size[0], img_size[1])

    n_hits = df["hit_eos"].nunique() if not df.empty else 0
    n_rows = len(df)
    n_in_chembl = int(df["in_chembl"].sum()) if not df.empty else 0

    parts: list[str] = []
    parts.append("""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>EOS Analogue Discovery Report</title>
<style>
body { font-family: Arial, sans-serif; margin: 24px; background: #f8f9fa; color: #222; }
h1 { color: #2c3e50; }
h2 { color: #34495e; border-bottom: 2px solid #3498db; padding-bottom: 4px; margin-top: 40px; }
.summary { background: #fff; border: 1px solid #ddd; border-radius: 6px; padding: 16px; margin-bottom: 24px; }
.summary span { margin-right: 24px; font-size: 1.05em; }
.hit-block { background: #fff; border: 1px solid #ccc; border-radius: 8px; padding: 20px; margin-bottom: 32px; }
.hit-header { display: flex; align-items: flex-start; gap: 24px; margin-bottom: 16px; }
.hit-meta { font-size: 0.95em; }
.hit-meta dt { font-weight: bold; color: #555; margin-top: 6px; }
.hit-meta dd { margin: 0 0 4px 0; font-family: monospace; font-size: 0.9em; }
table { border-collapse: collapse; width: 100%; font-size: 0.88em; }
th { background: #2c3e50; color: #fff; padding: 8px 10px; text-align: left; }
td { padding: 6px 10px; border-bottom: 1px solid #eee; vertical-align: middle; }
tr:nth-child(even) { background: #f4f6f8; }
.no-img { color: #aaa; font-style: italic; }
.badge { display: inline-block; padding: 2px 8px; border-radius: 10px; font-size: 0.8em; font-weight: bold; }
.badge-green { background: #d5f5e3; color: #1e8449; }
.badge-grey  { background: #e8e8e8; color: #666; }
.sim-high { color: #1e8449; font-weight: bold; }
.sim-mid  { color: #d68910; }
.sim-low  { color: #999; }
</style>
</head>
<body>
""")

    parts.append("<h1>EOS Analogue Discovery Report</h1>\n")
    parts.append('<div class="summary">')
    parts.append(
        "<span><strong>Source:</strong> " + str(analogues_file) + "</span>"
        "<span><strong>Hits:</strong> " + str(n_hits) + "</span>"
        "<span><strong>Analogue rows:</strong> " + str(n_rows) + "</span>"
        "<span><strong>Also in ChEMBL:</strong> " + str(n_in_chembl) + "</span>"
    )
    parts.append("</div>\n")

    if df.empty:
        parts.append("<p><em>No analogue data found.</em></p>")
        parts.append("</body></html>")
        return "".join(parts)

    for hit_eos, group in df.groupby("hit_eos", sort=False):
        hit_row = group.iloc[0]
        hit_smiles = str(hit_row.get("hit_canonical_smiles", "") or "")
        hit_ic50 = _fmt(hit_row.get("hit_ic50"))

        hit_b64 = _mol_to_png_b64(hit_smiles, hit_img_size)
        hit_img = _img_tag(hit_b64, str(hit_eos), hit_img_size)

        parts.append('<div class="hit-block">')
        parts.append("<h2>Hit: " + str(hit_eos) + "</h2>")
        parts.append('<div class="hit-header">')
        parts.append(hit_img)
        parts.append('<dl class="hit-meta">')
        parts.append("<dt>EOS ID</dt><dd>" + str(hit_eos) + "</dd>")
        parts.append("<dt>IC50</dt><dd>" + (hit_ic50 if hit_ic50 else "N/A") + "</dd>")
        parts.append("<dt>SMILES</dt><dd>" + hit_smiles + "</dd>")
        parts.append("</dl>")
        parts.append("</div>")  # hit-header

        n_ana = len(group)
        n_ana_chembl = int(group["in_chembl"].sum())
        parts.append(
            "<p><strong>" + str(n_ana) + "</strong> EOS analogues &nbsp;|&nbsp; "
            "<strong>" + str(n_ana_chembl) + "</strong> also in ChEMBL</p>"
        )

        parts.append("<table>")
        parts.append(
            "<tr><th>Structure</th><th>EOS ID</th><th>IC50</th>"
            "<th>Tanimoto</th><th>ChEMBL</th></tr>"
        )

        for _, ana in group.iterrows():
            ana_smiles = str(ana.get("analogue_smiles", "") or "")
            ana_eos = str(ana.get("analogue_eos", ""))
            ana_ic50 = _fmt(ana.get("analogue_ic50"))
            sim_val = ana.get("similarity", 0)
            try:
                sim_f = float(sim_val)
            except (TypeError, ValueError):
                sim_f = 0.0
            sim_str = "{:.3f}".format(sim_f)
            if sim_f >= 0.7:
                sim_cls = "sim-high"
            elif sim_f >= 0.5:
                sim_cls = "sim-mid"
            else:
                sim_cls = "sim-low"

            img_b64 = _mol_to_png_b64(ana_smiles, tbl_img_size)
            img_html = _img_tag(img_b64, ana_eos, tbl_img_size)
            chembl_html = _chembl_cell(ana)

            parts.append(
                "<tr>"
                "<td>" + img_html + "</td>"
                "<td>" + ana_eos + "</td>"
                "<td>" + (ana_ic50 if ana_ic50 else "") + "</td>"
                '<td><span class="' + sim_cls + '">' + sim_str + "</span></td>"
                "<td>" + chembl_html + "</td>"
                "</tr>"
            )

        parts.append("</table>")
        parts.append("</div>")  # hit-block

    parts.append("</body></html>")
    return "".join(parts)


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option("--analogues-file", default="reports/eos_analogues.csv", show_default=True,
              type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--output", default="reports/eos_analogues_report.html", show_default=True,
              type=click.Path(path_type=Path))
@click.option("--img-width", default=200, show_default=True, type=int)
@click.option("--img-height", default=150, show_default=True, type=int)
@click.option("--verbose", is_flag=True, default=False)
def main(
    analogues_file: Path,
    output: Path,
    img_width: int,
    img_height: int,
    verbose: bool,
) -> None:
    """Render an HTML analogue report from eos_analogues.csv."""
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(asctime)s %(levelname)s: %(message)s",
    )

    df = pd.read_csv(analogues_file)
    log.info("Loaded %d rows from %s", len(df), analogues_file)

    html = build_report(df, analogues_file, img_size=(img_width, img_height))

    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(html, encoding="utf-8")
    click.echo("Wrote " + str(output))


if __name__ == "__main__":
    main()
