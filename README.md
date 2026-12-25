# Checking a public lanthanide solvent-extraction dataset

Code, row-level flags and numerical results for the manuscript
"Data Quality and Benchmark Accuracy in a Public Lanthanide Solvent-Extraction
Dataset" (Ryan Pan, ORCID 0009-0004-2839-6198).

The dataset is the supporting information of Liu et al., JACS Au 2022,
https://doi.org/10.1021/jacsau.2c00122, and is not redistributed in full.
`flags.csv` repeats its log D values and source numbers so that each flag can be
located.

## Run
1. Download `au2c00122_si_002.xlsx` from the article above into `data/`.
2. `python make_clean.py` (writes `liu2022_flagged.csv`)
3. `python paper/experiments.py` (cross-validation; writes `paper/results.json`, `paper/audit.json`)
4. `python paper/verify.py` (comparison with source publications)

Requires Python 3 with numpy and scikit-learn (run with Python 3.14.6, scikit-learn 1.10.0).
`paper/readings.csv` holds values read by eye from published plots, so it is
accurate only to about 0.1 log units.

Only 7 of the 45 sources were checked. A row without a flag is not confirmed correct.

## Licence
Code: MIT (see `LICENSE`).

Archived on Zenodo: https://doi.org/10.5281/zenodo.25631286
