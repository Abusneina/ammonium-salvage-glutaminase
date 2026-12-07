# Amendment 1.10 inputs

GDSC2 arm: run from the Goncalves et al. dtrace files, as Amendment 1.7.

PRISM arm (`prism_idx` mode): on 7 December 2026 the DepMap Public 26Q3 and PRISM 24Q2 files were not reachable from the
analysis machine, so the inputs were extracted in a browser from the DepMap portal and its download bucket:
the 13 module genes (portal expression dataset "Expression (Short-read) Public 26Q3"), the PRISM Repurposing primary
CB-839 values (BRD-K58070273-001-03-3), Model.csv (ModelID, OncotreeLineage, OnboardedMedia) and
CRISPRInferredSequenceGrowthRate.csv (Amendment 1.1 rule applied). The index, GLUL and ratio were standardized
across all 2,130 expression models exactly as in `stageC_H2.py`. The script refits the registered index first and
stops unless it reproduces the published estimate; it reproduced 0.0533 (SE 0.0759) and the outcome SD 0.8404.
Raw DepMap data are not redistributed here.
