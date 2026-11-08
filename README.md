# Ammonium salvage index and glutaminase-inhibitor response

Code, results and submission files for: *A transcriptional ammonium salvage index does not predict response to glutaminase inhibition in cancer cell-line screens: a pre-registered computational study* (A. M. Abusneina).

- Registration: https://osf.io/rtksx (protocol v1.2, Amendments 1 to 1.8)
- Raw data are public and not redistributed here (see the manuscript's Data availability statement).

## Layout
- `code/` analysis scripts (H2/H3/H5 in PRISM, GDSC2 replication, Stage A single-cell, Stage B projection, Stage E survival, `review/` post hoc reviewer analyses, `figures/`, `manuscript/` document builders)
- `results/` output tables, including `results/review/`
- `submission_medical_oncology/` manuscript, Online Resource 1, figures, cover letter

## Computational environment
Python 3.13.18; numpy 2.5.3; pandas 2.3.3; scipy 1.18.1; statsmodels 0.15.0; scikit-learn 1.9.1; scanpy 1.12.5; harmonypy 2.1.0; lifelines 0.30.3; matplotlib 3.11.2. Node.js 22.23.4 with docx for document generation. R 4.6.2 (author's computer) for extraction of the Kinker et al. cell-line single-cell data.

## Reproducing the post hoc reviewer analyses
```
python3 code/review/review_phase1.py <DepMap 26Q3 folder> results/review
python3 code/review/review_phase1b.py <Goncalves et al. dtrace data folder> results/review
```
The random-effects functions were checked against `statsmodels.stats.meta_analysis.combine_effects`.

## Use of AI tools
Analysis scripts and manuscript drafts were written and run with Claude (Anthropic) under the registered protocol; the author reviewed all scripts, outputs and text.
