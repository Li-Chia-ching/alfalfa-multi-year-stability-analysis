# alfalfa-multi-year-stability-analysis

Analysis code for the cohort-specific, multi-year evaluation of 82 alfalfa
(*Medicago sativa* L.) genotypes established in 2001 (43 genotypes) and 2002
(41 genotypes) at one location, observed from 2002 to 2005. The repository
holds the re-analysis prepared for Round 2 of the NZCHS manuscript 7322132
(version 3.2.0). Version 3.1.0 is kept on the release page for the record.

The pipeline reads a Zenodo data archive and writes result tables and ten
publication figures (Figs. 1-7, S1-S3). Every number in every figure is read
from a result table; nothing is typed in by hand.

## What version 3.2.0 changes

| Item | 3.1.0 | 3.2.0 |
|---|---|---|
| Genotype BLUP | intercept + genotype effect (8.29 for 2002 fresh weight, a 2-unit offset) | marginal year mean + genotype effect; SE and 95% prediction limits from `ranef(condVar = TRUE)` |
| 2002 fresh/dry weight swaps | corrected silently | logged record by record (`02_qc_log_2002_fw_dw_swaps.csv`, 162 records) |
| Block (replicate) term | absent | sensitivity analysis with three model settings |
| Heritability | one formula | classic, classic + V_plot, Cullis (PEV) and AR(1) residual estimators |
| G x Y share | not reported | V_GY / V_G (%) and likelihood-ratio tests; BLUP and entry-mean correlations with 95% CI |
| Stability indices | ASV only | ASV and GGE distance to the ideal genotype, with rankings |
| Figures | matplotlib + adjustText | matplotlib only, with a label-placement routine that keeps labels inside the axes and free of overlaps |

## Requirements

- Python (tested with 3.13) with `numpy`, `pandas`, `matplotlib`, `openpyxl`
  (script 01 only), `pillow`, `pyyaml`. See `environment.yml`.
- R (tested with 4.6.1) with `lme4`, `lmerTest`, `nlme`. Exact versions used for the
  manuscript are listed in `sessionInfo.txt` (lme4 2.0-6, lmerTest 3.2-1,
  nlme 3.1-170).

```r
install.packages(c("lme4", "lmerTest", "nlme"))
```

## Input

Download the Zenodo archive (four CSV files plus `SHA256SUMS.txt`) and point
`data_dir` in `config.yaml` at the directory that holds them. The archive is
the only input for scripts 02-06. Script 01 additionally needs the original
field workbook, which is not distributed.

## Usage

Edit `config.yaml` (paths are relative to the file itself), then:

```bash
python run_all.py              # scripts 02-06, then tests/verify_outputs.py
python run_all.py --skip-tests # scripts only
```

Individual scripts accept `--data`, `--results` and `--out` arguments; see the
header of each file. On Windows, call `Rscript` through the `rscript` key of
`config.yaml` when it is not on `PATH`.

## Pipeline

| Script | Purpose | Main outputs |
|---|---|---|
| `01_build_cutting_level.py` | Read the four yearly sheets of the field workbook into one cutting-level table; cross-check against the summary sheet | `01_raw_cutting_level_data.csv` |
| `02_qc_and_aggregate.py` | Swap the 2002 records with dry weight > fresh weight (logged); average cuttings to plot x year | `02_qc_log_2002_fw_dw_swaps.csv`, `03_clean_plot_year_wide.csv`, `cutting_metadata_summary.csv` |
| `03_main_models.R` | Cohort-specific mixed models `trait ~ year_f + (1|genotype) + (1|genotype:year_f) + (1|plot)`, BLUPs with prediction limits, V_GY / V_G and LRTs, trait correlations with CI | `variance_components_by_cohort.csv`, `BLUP_final_by_cohort.csv`, `BLUP_correlation_by_cohort.csv`, `same_stand_age_summary.csv` |
| `04_block_heritability_sensitivity.R` | Add the replicate term in two settings; four heritability estimators; AR(1) residual model | `block_sensitivity_comparison.csv`, `heritability_multi_method.csv` |
| `05_stability_indices.py` | AMMI and GGE on the 2001 cohort; ASV and GGE distance to the ideal genotype | `stability_indices_2001_cohort.csv`, biplot coordinates |
| `06_make_figures.py` | Figs. 1-7 and S1-S3 as PDF, 600 dpi PNG and TIFF | `figures/`, `figure_manifest.csv` |
| `tests/verify_outputs.py` | Independent checks on the outputs and a scan for machine-specific paths | PASS/FAIL table |

## Model notes

1. Each cohort is analysed separately because the two cohorts were never
   observed at the same stand age in different calendar years.
2. The BLUP of a genotype is the fixed-effect intercept plus the mean of the
   year effects (the reference year contributes 0) plus the conditional mode
   of the genotype effect. The mean of the genotype BLUPs therefore equals the
   marginal year mean, not the intercept of the reference year.
3. The 2002-cohort fresh-weight genotypic variance is estimated at the boundary
   (0) without a block term. With a replicate term the estimate becomes 0.46
   and the heritability 0.45. Both results are reported; the choice is a
   decision for the authors, documented in the audit summary.
4. The LRTs for variance components are fitted by maximum likelihood and are
   conservative at the boundary.

## Data availability

The data archive is deposited on Zenodo (see `CITATION.cff` for the software
DOI). The original field workbook is available from the authors on reasonable
request.

## Licence

MIT (see `LICENSE`). The data archive carries its own licence, stated in its
README.

## Citation

Li, J. (2026). alfalfa-multi-year-stability-analysis (v3.2.0). Zenodo.
