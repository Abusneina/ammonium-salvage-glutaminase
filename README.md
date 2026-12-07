# Ammonium salvage index and glutaminase-inhibitor response

Code, results and submission files for: *A transcriptional ammonium salvage index does not predict response to glutaminase inhibition in cancer cell-line screens: a pre-registered computational study* (A. M. Abusneina).

- Registration: https://osf.io/rtksx (protocol v1.2, Amendments 1 to 1.10). Amendments 1 to 1.6 were entered on that record before the analyses they govern; Amendments 1.7, 1.8 and 1.9 were written before their analyses (5 November 2026, 5 November 2026 and 6 December 2026) and entered retrospectively on 6 December 2026, as the registration update states. Amendment 1.10 (7 December 2026) was registered before its analyses; it restores the GLS:GLUL arm of the registered H2 benchmark and adds a post hoc precision calculation (`code/amendment_1_10/`, `results/amendment_1_10/`). All amendment documents are in `registration/`.
- Raw data are public and not redistributed here (see the manuscript's Data availability statement).

## Layout
- `code/` analysis scripts (H2/H3/H5 in PRISM, GDSC2 and BPTES/GDSC1 replications, Stage A single-cell, Stage B projection, Stage E survival, `review/` post hoc reviewer analyses, `figures/`, `manuscript/` document builders)
- `results/` output tables, including `results/review/`
- `submission_medical_oncology/` manuscript, Online Resource 1, figures, cover letter

## Computational environment
Python 3.13.18; numpy 2.5.3; pandas 2.3.3; scipy 1.18.1; statsmodels 0.15.0; scikit-learn 1.9.1; scanpy 1.12.5; harmonypy 2.1.0; lifelines 0.30.3; matplotlib 3.11.2. Node.js 22.23.4 with docx for document generation. R 4.6.2 (author's computer) for extraction of the Kinker et al. cell-line single-cell data.

## Reproducing the post hoc reviewer analyses
```
python3 code/review/review_phase1.py <DepMap 26Q3 folder> results/review
python3 code/review/review_phase1b.py <Goncalves et al. dtrace data folder> results/review
```
```

## Reproducing the second-inhibitor arm (Amendment 1.9)
```
python3 -I code/replication/bptes_gdsc1.py <Goncalves et al. dtrace data folder> <GDSC1_fitted_dose_response_27Oct23.xlsx> results/replication
```
BPTES was screened to 10 uM, and only 13.0% of the 645 analyzed lines have an IC50 within that range, so by the rule fixed in Amendment 1.9 this arm is reported as uninformative about the hypothesis rather than as a further null result.

The random-effects functions were checked against `statsmodels.stats.meta_analysis.combine_effects`.

## Use of AI tools
Analysis scripts and manuscript drafts were written and run with Claude (Anthropic) under the registered protocol; the author reviewed all scripts, outputs and text.
