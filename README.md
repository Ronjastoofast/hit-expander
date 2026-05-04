# ECBD Hit Expander

A lightweight cheminformatics pipeline for hit selection and analogue discovery from ECBD-style compound screening datasets. Given a set of top hits ranked by IC50 or dose-response activity, it finds structurally similar purchasable compounds, queries ChEMBL for known bioactivity data, and cross-references results against the original EOS screening library.

---

## Features

- **Hit selection** — rank compounds by IC50 (ascending) or dose-response activity (ascending/descending); handles replicates and multi-concentration filtering
- **Analogue search** — Morgan fingerprint (ECFP4, radius=2, 2048-bit) / Tanimoto similarity against a candidate library
- **Analogue ChEMBL annotation** — per-analogue ChEMBL lookup: enriches `analogues.csv` with match status, ChEMBL ID, preferred name, known targets, and activity/assay counts; cached by SMILES
- **ChEMBL enrichment** — nearest-neighbour search via the ChEMBL REST API; retrieves bioactivity counts, assay counts, and known targets; results cached per-hit
- **EOS cross-reference** — exact canonical SMILES match between ChEMBL neighbours and the original EOS dataset, with IC50 annotation
- **EOS analogue search** — Morgan/Tanimoto search within the EOS dataset itself; annotates hits with ChEMBL match status
- **HTML reports** — self-contained reports with inline RDKit structure images for analogues (with optional ChEMBL annotations), ChEMBL enrichment, and EOS analogues
- **Markdown summary** — concise run report with compound counts, concentration statistics, and ranking rationale

---

## Workflow

```
ic50_results.csv ──► hit selection ──► analogues.csv ──► analogue ChEMBL annotation
        │                                   │                           │
        │                                   └── (enriched analogues.csv + detailed HTML report)
        │
        └──► ChEMBL enrichment ──► chembl_enrichment.csv
                    │                       │
                    │               ChEMBL HTML report
                    │
                    └──► EOS cross-reference ──► chembl_eos_matches.csv
                    └──► EOS analogue search ──► eos_analogues.csv
                                                        │
                                                EOS analogue HTML report
```

---

## Installation

Requires Python >= 3.10 and [uv](https://github.com/astral-sh/uv).

```bash
git clone <repo-url>
cd hit-expander
uv sync --extra dev
```

Or with pip:

```bash
pip install -e ".[dev]"
```

---

## Example Commands

### 1. Hit selection and analogue search (IC50 input)

```bash
ecbd-hit-expander-ic50 \
  --ic50-file       ic50_results.csv \
  --candidate-file  data/raw/candidates.csv \
  --output-dir      reports \
  --top-hits        50 \
  --top-analogues   50
```

Expected columns in `ic50_results.csv`: `eos`, `smiles`, `IC50`.

### 2. Analogue HTML report

```bash
ecbd-hit-expander-html-report \
  --analogues-file reports/analogues.csv \
  --output         reports/detailed_analogue_report.html
```

### 2b. Analogue ChEMBL annotation (optional)

Enriches `analogues.csv` in-place with ChEMBL nearest-neighbour data per analogue structure.
Re-run the HTML report afterwards to include the new columns.

```bash
ecbd-hit-expander-analogue-chembl \
  --analogues-file reports/analogues.csv \
  --output         reports/analogues.csv \
  --threshold      90

ecbd-hit-expander-html-report \
  --analogues-file reports/analogues.csv \
  --output         reports/detailed_analogue_report.html
```

The HTML report auto-detects ChEMBL columns and adds a **ChEMBL** column to each analogue table
showing match status, ChEMBL ID (linked), preferred name, activity/assay counts, and known targets.

### 3. ChEMBL enrichment

```bash
ecbd-hit-expander-chembl \
  --hits-file       reports/hits.csv \
  --output          reports/chembl_enrichment.csv \
  --threshold       70 \
  --max-per-hit     5 \
  --append-to-report reports/report.md
```

### 4. EOS cross-reference

```bash
ecbd-hit-expander-eos-match \
  --eos-file        ic50_results.csv \
  --enrichment-file reports/chembl_enrichment.csv \
  --output          reports/chembl_eos_matches.csv
```

### 5. ChEMBL enrichment HTML report

```bash
ecbd-hit-expander-chembl-html \
  --enrichment-file reports/chembl_enrichment.csv \
  --matches-file    reports/chembl_eos_matches.csv \
  --hits-file       reports/hits.csv \
  --output          reports/detailed_chembl_report.html
```

### 6. EOS analogue search

```bash
ecbd-hit-expander-eos-analogues \
  --hits-file    reports/hits.csv \
  --eos-file     ic50_results.csv \
  --chembl-file  reports/chembl_enrichment.csv \
  --output       reports/eos_analogues.csv

ecbd-hit-expander-eos-analogues-html \
  --analogues-file reports/eos_analogues.csv \
  --output         reports/eos_analogues_report.html
```

### Legacy: dose-response screening input

```bash
ecbd-hit-expander \
  --screening-file  EOS_data.csv \
  --candidate-file  data/raw/candidates.csv \
  --output-dir      reports \
  --top-hits        25 \
  --top-analogues   50 \
  --activity-col    value \
  --activity-direction descending
```

---

## Outputs

| File | Description |
|---|---|
| `reports/hits.csv` | Top hits with Lipinski descriptors |
| `reports/analogues.csv` | (hit, analogue) pairs with Tanimoto scores; optionally enriched with ChEMBL annotation columns |
| `reports/detailed_analogue_report.html` | Analogue report with inline structure images; includes ChEMBL column when annotation has been run |
| `reports/chembl_enrichment.csv` | ChEMBL nearest neighbours per hit |
| `reports/chembl_eos_matches.csv` | ChEMBL neighbours matched back to EOS library |
| `reports/detailed_chembl_report.html` | ChEMBL enrichment report with structure images |
| `reports/eos_analogues.csv` | EOS-internal analogue search results |
| `reports/eos_analogues_report.html` | EOS analogue report with structure images |
| `reports/report.md` | Pipeline summary (counts, concentrations, ranking notes) |

---

## Project Structure

```
hit-expander/
├── src/ecbd_hit_expander/
│   ├── pipeline.py                   # CLI entry points (dose-response and IC50)
│   ├── hits.py                       # Hit selection algorithms
│   ├── io.py                         # CSV loaders and SMILES standardisation
│   ├── similarity.py                 # Morgan fingerprints, Tanimoto search
│   ├── descriptors.py                # Lipinski/physicochemical descriptors
│   ├── standardise.py                # RDKit canonical SMILES
│   ├── chembl_enrich.py              # ChEMBL API enrichment for hits (standalone workflow)
│   ├── chembl_analogue_enrich.py     # Per-analogue ChEMBL annotation
│   ├── eos_match.py                  # EOS cross-reference
│   ├── eos_analogues.py              # EOS-internal analogue search
│   ├── report.py                     # Markdown summary report
│   ├── report_html.py                # Analogue HTML report
│   ├── report_chembl_html.py         # ChEMBL HTML report
│   └── report_eos_analogues_html.py  # EOS analogue HTML report
├── tests/
├── pyproject.toml
└── SPEC.md
```

---

## Technologies

| Tool | Role |
|---|---|
| [RDKit](https://www.rdkit.org/) | SMILES canonicalisation, Morgan fingerprints, structure rendering |
| [pandas](https://pandas.pydata.org/) | Data loading, aggregation, output |
| [ChEMBL web resource client](https://github.com/chembl/chembl_webresource_client) | ChEMBL REST API |
| [click](https://click.palletsprojects.com/) | CLI interface |
| [uv](https://github.com/astral-sh/uv) | Dependency management |
| [ruff](https://docs.astral.sh/ruff/) | Linting and formatting |
| [pytest](https://pytest.org/) | Testing |

---

## Development

```bash
uv run pytest          # run tests
uv run ruff check .    # lint
uv run ruff format .   # format
```

---

## Development Notes

This project was developed iteratively using an agentic coding workflow (Claude Code / Claude Cowork), with each feature implemented as a focused, incremental addition. The pipeline is intentionally lightweight: no ML models, no external databases beyond ChEMBL, no dashboards. All heavy lifting is done by RDKit and pandas.

---

## Future Work

- Salt stripping and tautomer canonicalisation in the standardisation step
- Tanimoto threshold filtering (currently returns top-k regardless of score)
- Purchasability check against live vendor APIs (ZINC, Enamine)
- Stereo-aware fingerprint mode (currently ignores stereochemistry)
- Batch ChEMBL bioactivity retrieval for richer activity profile tables
