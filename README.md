# Ammonium salvage index and glutaminase inhibitor response (Paper A)

Code, results and registration documents for a pre-registered computational study.
Registration: OSF osf.io/rtksx (protocol v1.2, Amendments 1 to 1.7).
Author: Abdelmuhsen M. Abusneina, PhD, University of Benghazi (ORCID 0000-0001-9909-5588).

## Contents
- `registration/`  protocol v1.2 and Amendments 1 to 1.7 (Word).
- `manuscript/`    current manuscript draft (Word).
- `code/stageA`    malignant-cell states: loading, QC, per-tumor NMF, 54-solution clustering grid, consensus, discovery to validation matching.
- `code/stageC`    H2 association and GLUL benchmark, sensitivity, H3, H4, H5, metabolomics.
- `code/stageE`    TCGA survival models and robustness checks.
- `code/replication` GDSC2 replication of H2 (Amendment 1.7).
- `code/figures`   figure script.
- `results/`       output tables and summaries used in the manuscript.
- `figures/`       Figures 1 to 8 (PNG).

## Data (not included)
All inputs are public and must be downloaded from the original sources:
PRISM Repurposing 24Q2 and DepMap Public 26Q3 (Broad), CCLE metabolomics, TCGA Clinical Data Resource and PanCanAtlas,
MSigDB Hallmark v7.0, the Curated Cancer Cell Atlas with the six single-cell studies (Chan 2021, Xing 2021, Pal 2021,
Bassez 2021, Hwang 2022, Steele 2020), and GDSC2 CB-839 response with Sanger RNA-seq as distributed by Goncalves et al. 2020
(Mol Syst Biol 16:e9405). The GDSC drug sheet marks CB-839 as not web-released; the per-model analysis table from this
screen is therefore not included. Confirm permission with the data owner before posting it.

## Run order
Stage C (`code/stageC`), Stage E (`code/stageE`), Stage A (`code/stageA`: `load_malignant.py`, `stageA_discover.py` per study,
`stageA_match.py` per pair), replication (`code/replication/gdsc_replication.py DATA_DIR OUT_DIR`), then `code/figures/make_figs.py`.
Scripts expect the directory layout described in their headers; paths may need editing.

## Main results
H2 null in PRISM (random-effects slope 0.053, 95% CI -0.095 to 0.202) and in GDSC2 (standardized slope -0.033, 95% CI -0.199 to 0.132).
The index adds nothing to GLUL expression in either screen. See the manuscript for all tests and deviations.
