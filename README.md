# ReutRaizman-sc_gt
# MISTIC Visit-1 Structural Connectivity Graph Theory

Manuscript analyses for pediatric TBI (pTBI) vs healthy controls (HC) using SIFT2-weighted structural connectomes and graph-theory metrics (strength and efficiency).

## Main script

`MISTIC_V1_SC_GT_clean.R` — paper-only pipeline (preferred).

Related scripts (not for the final manuscript run):
- `MISTIC_V1_SC_GT_plssex.R` — full development script the clean version was based on
- `MISTIC_V1_SC_GT_final.R` — older PLS specification (do not use for the current paper)
- `MISTIC_V1_SC_GT_pat.R` — PATclean sensitivity (optional)
- `MISTIC_V1_SC_GT_inv.R` — volume-normalized connectomes (exploratory; not used in the paper)

## Requirements

- R 4.6.0 (or compatible)
- Packages: `haven`, `readr`, `dplyr`, `tidyr`, `effectsize`, `pls`, `RVAideMemoire`, `ggplot2`, `ggpubr`, `patchwork`

## Inputs

| File | Role |
|------|------|
| `.../Behav/MISTIC_allvisits_behav.sav` | Behavior / clinical (Visit 1) |
| `.../GT_V1_SC_num/global_norm_V1_SC_num.csv` | Global metrics (`vpos`, `eff`, `cc`) |
| `.../GT_V1_SC_num/local_norm_V1_SC_num_spos.csv` | Regional strength (84 regions) |
| `.../GT_V1_SC_num/local_norm_V1_SC_num_eff.csv` | Regional efficiency (84 regions) |

Paths are set at the top of `MISTIC_V1_SC_GT_clean.R`.

## Sample

- Scanned sample: non-missing global strength (`vpos`), Visit 1
- Typical N = 142 (69 HC, 73 pTBI)
- Covariates in primary models: age and sex
- Acute injury severity: continuous PTA (days), not mild / moderate–severe groups in the models

## What the clean script runs

1. **Demographics** — age, sex, puberty, ADHD; PTA summary  
2. **Clinical** — RPQ group difference; RPQ ~ PTA within pTBI  
3. **Global GT** — strength, efficiency, clustering; PTA and symptom associations within pTBI  
4. **Sex sensitivity** — group × sex interactions (global strength, efficiency; frontal pole)  
5. **Local GT** — group FDR screens; left frontal pole; PTA FDR screens; Table 1 region–symptom tests  
6. **PLS** — age and sex residualized from X and Y before PLS  
   - Efficiency / strength × (group+symptoms) and (symptoms+PTA within pTBI)  
   - Efficiency symptoms-only within pTBI  
   - Permutation: `RVAideMemoire::MVA.test` (Q², 3 components, 10-fold CV, 1000 permutations)  
   - Stable regions: VIP > 1 and \|BSR\| > 2  
7. **Figures 1–3** written to the manuscript folder  

## Outputs

Written to  
`/media/neuro/C_BIRD/LivnyLab/Research/MISTIC/Management/Manuscripts_MISTIC/SC_GT/`

- `Figure_1_Clinical_Outcomes.png`
- `Figure_2_Global_Network.png`
- `Figure_3_PLS_efficiency_plssex.png`
- `PLS_variance_report.csv`
- `PLS_region_contributions.csv`
- `PLS_analysis_notes.txt`

## How to run

```r
source("MISTIC_V1_SC_GT_clean.R")
```
PLS permutation and bootstrap steps are slow (on the order of minutes).

## Analysis notes
- Report cross-validated **Q²** from the permutation test, not in-sample R².

## Contact / project

C.BIRD center — MISTIC structural connectivity graph-theory manuscript (SC_GT).
