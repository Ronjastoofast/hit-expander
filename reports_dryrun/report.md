# ECBD Hit Expander - Run report

## Inputs

- Screening file: `EOS_data.csv`
- Candidate library: `data/raw/candidates.csv`

## Counts

- Raw screening rows: **3158**
- Valid screening molecules: **3158**
- Unique compounds: **200**
- Eligible compounds (tested at >=2 concentrations): **199**
- Removed single-concentration compounds: **1**
- Selected hits: **25**
- Candidate molecules: **40**
- Analogue rows returned: **953**

## Selected concentrations among hits

- Min: **0.0125**
- Max: **0.1625**
- Unique values: **2**

## Ranking

Hits are selected from compounds tested at **two or more** unique concentrations. For each eligible compound, all replicate rows at that compound's lowest tested concentration are aggregated to a `mean_activity` and `std_activity` (sample standard deviation, `ddof=1`). Compounds are ranked by `mean_activity`. `std_activity` is left empty when only one replicate exists at the selected dose. Compounds tested at a single concentration are excluded from ranking and reported separately below.

## Polarity

Activity column: `value`, direction: **descending**. Higher values are treated as stronger / more potent. Switch back to `--activity-direction ascending` if low values mean stronger inhibition in your data.

## Removed single-concentration compounds

**1** of **200** compounds (**0.5%**) were tested at only one unique concentration and were excluded from hit ranking and analogue search. They are listed below for inspection.

| eos | compound_name | tested_concentration | replicate_count | mean_activity | std_activity |
|---|---|---:|---:|---:|---:|
| EOS22169 |  | 50 | 1 | 97.47 |  |

## Limitations

This is a Morgan-fingerprint / Tanimoto structural analogue search. It is not a prediction of biological activity, ADMET, or a purchase recommendation. Tanimoto similarity is a structural heuristic; close neighbours of a hit may have very different on-target behaviour. The candidate list is taken at face value from the input file with no live vendor/purchasability check. No salt stripping, tautomer canonicalisation, or stereo handling is performed.
