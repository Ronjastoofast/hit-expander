# ECBD Hit Expander — SPEC

## Project goal

Take an ECBD-style luciferase/luciferin inhibitor screening dataset, pick the strongest hits, and expand each hit into a list of purchasable analogues drawn from a ZINC library, ranked by Morgan-fingerprint Tanimoto similarity. Output a single tidy CSV plus a short Markdown summary so the result is easy to inspect, share, and re-run.

This is a portfolio project: clarity, reproducibility, and small surface area matter more than scale or completeness.

## Input files

Both files are committed under `data/` as small samples so the pipeline runs end-to-end out of the box. Users swap in larger files of the same shape for real runs.

- `data/ecbd_screen.csv` — ECBD-format screening export (custom column layout, see below).
- `data/zinc_library.smi` — purchasable-compound library exported from a ZINC tranche. Whitespace-delimited SMILES file with at minimum a SMILES column and an identifier column.

## Expected columns

### `data/ecbd_screen.csv`

Long format — one row per (compound, concentration) pair. A single compound appears multiple times, once per dose tested.

| Column          | Type    | Notes                                                       |
|-----------------|---------|-------------------------------------------------------------|
| `eos`           | string  | ECBD compound identifier (primary key candidate).           |
| `control`       | string  | Control flag/category. **Ignored** by this pipeline.        |
| `compound_name` | string  | Human-readable name, optional.                              |
| `smiles`        | string  | Compound SMILES. Required.                                  |
| `inchikey`      | string  | Optional, used as a tiebreaker for dedup if needed.         |
| `concentration` | float   | Dose (µM assumed; unit not enforced).                       |
| `activity`      | float   | % activity. **Lower = stronger inhibition.** Required.      |
| `value`         | float   | Raw assay readout. Carried through but not used for ranking.|

### `data/zinc_library.smi`

Whitespace-delimited, no header by default (RDKit `SmilesMolSupplier` convention).

| Field    | Type   | Notes                                |
|----------|--------|--------------------------------------|
| smiles   | string | Required, first field.               |
| zinc_id  | string | Required, second field. Used as analogue identifier in outputs. |

## Assumptions

- **Activity polarity.** `activity` is % remaining signal: low values = strong inhibitor. Ranking is ascending.
- **Hit selection.** For each compound, take the row at its **lowest tested concentration** (most stringent dose at which an effect is still observed). Sort those rows ascending by `activity` and keep the top 25. Ties broken by `eos`.
- **Control column.** Ignored. All rows participate in hit selection.
- **Standardisation.** Only invalid/unparseable SMILES are dropped (with a logged count). No salt stripping, neutralisation, or fragment selection — the dataset is assumed to be reasonably clean already. This keeps the standardisation stage minimal and easy to extend later.
- **Similarity.** Morgan fingerprint, radius 2, 2048 bits (i.e. ECFP4-like). Tanimoto similarity, top 50 per hit, no minimum-similarity floor.
- **Descriptors.** Lipinski set only: MW, logP (Crippen), HBD, HBA, rotatable bonds. Computed for both hits and analogues.
- **Identical matches.** A ZINC compound that happens to be a hit (Tanimoto = 1.0) is kept in the analogue list — flagging is left for downstream inspection.
- **Output report.** Although the primary deliverable is `analogues.csv`, a minimal `report.md` is also produced because the original task asked for "a CSV and Markdown report". The Markdown is short and derived from the CSV; it isn't load-bearing.

## Output files

- `outputs/hits.csv` — one row per selected hit, with `eos`, standardised `smiles`, the activity row used for ranking (`concentration`, `activity`), and Lipinski descriptors.
- `outputs/analogues.csv` — **primary deliverable**. Long format, one row per (hit, analogue) pair.

  Columns: `hit_eos`, `hit_smiles`, `analogue_zinc_id`, `analogue_smiles`, `tanimoto`, `mw`, `logp`, `hbd`, `hba`, `rotatable_bonds`.

  Up to 50 rows per hit. Hits with fewer than 50 analogues in the library return whatever is available.
- `outputs/report.md` — short summary: counts (compounds in, rows dropped, hits selected, library size, analogues per hit min/median/max), and a per-hit mini-table of the top 5 analogues.

## Pipeline stages

1. **Load** ECBD CSV. Validate required columns are present.
2. **Standardise** SMILES via RDKit. Drop rows where the SMILES fails to parse; log the count.
3. **Select hits.** For each `eos`, take its row at the minimum `concentration`. Sort ascending by `activity`. Keep top 25.
4. **Load** ZINC library via `SmilesMolSupplier`. Drop unparseable entries with a logged count.
5. **Fingerprint** hits and library compounds (Morgan r=2, 2048 bits).
6. **Similarity search.** For each hit, compute Tanimoto against every library compound; keep the top 50.
7. **Compute descriptors** (Lipinski set) for hits and for the analogues that survive step 6.
8. **Write outputs.** `hits.csv`, `analogues.csv`, and `report.md` under `outputs/`.

## Tests

Pytest under `tests/`. Goal: fast, deterministic, no network.

- `test_standardise.py` — unit tests for the SMILES-standardisation function: valid SMILES round-trip, invalid SMILES return `None`, empty/whitespace input returns `None`, structures parse to canonical SMILES.
- `test_descriptors.py` — unit tests for the descriptor function: known reference compounds (e.g. caffeine, ibuprofen) produce Lipinski values within tolerance of published numbers; output dict has the expected keys; invalid input raises or returns `None` consistently.

Hit selection, similarity search, and end-to-end behaviour are out of scope for the test suite per the user's choice; correctness there is verified by inspecting the outputs of a real run.

## Known limitations

- No salt stripping, tautomer canonicalisation, or stereochemistry handling. Salts and mixtures in the input may slightly skew similarity scores.
- Activity polarity is hard-coded (low = active). An agonist or activator screen would need a sign flip.
- Hit selection uses only the lowest-concentration row per compound. Dose-response shape (e.g. flat curves, bell-shapes) is not assessed.
- Tanimoto top-50 has no minimum-similarity floor. A hit with no close neighbours in the library still gets 50 weakly-similar analogues.
- ZINC purchasability is taken on faith from the library file; no live vendor check.
- Descriptors are limited to the Lipinski set. No PAINS/QED/structural-alert filtering.
- The pipeline runs in memory. Library scale is bounded by available RAM (comfortable up to ~1M compounds with 2048-bit fingerprints; beyond that, switch to chunked similarity search).
