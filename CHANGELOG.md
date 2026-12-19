# Changelog

All notable changes to this project are documented here. The format follows
Keep a Changelog; versions follow semantic numbering.

## [3.2.0] - 2026-12-18

Re-analysis prepared for Round 2 (major revision) of NZCHS manuscript 7322132.

### Fixed

- Genotype BLUPs were centred on the intercept of the reference year. They are
  now centred on the marginal mean across years, so the mean BLUP of a cohort
  equals its observed mean (2002 fresh weight: 10.29 instead of 8.29).
  Rankings within a trait are unchanged.
- 162 records of 2002 (cuttings 2 and 3) had fresh and dry weight exchanged.
  The correction is now logged record by record before aggregation.

### Added

- Standard errors and 95% prediction limits for every BLUP (`ranef(condVar = TRUE)`).
- `cutting_metadata_summary.csv`: harvests per plot and year, harvest dates,
  number of plots with biomass data.
- Block sensitivity analysis (`block_sensitivity_comparison.csv`): primary
  model, model with a replicate term, model with replicate and replicate x year.
- Four heritability estimators (`heritability_multi_method.csv`): classic,
  classic with V_plot in the denominator, Cullis (PEV), AR(1) residual model.
- V_GY / V_G percentage and likelihood-ratio tests for G, G x Y and plot
  (`variance_components_by_cohort.csv`).
- Entry-mean correlations with 95% CI next to the BLUP correlations.
- GGE distance to the ideal genotype next to ASV (`stability_indices_2001_cohort.csv`).
- Figures S1-S3 (data curation, block sensitivity, heritability and correlation).
- `run_all.py`, `config.yaml` and `tests/verify_outputs.py`.

### Changed

- All figures are redrawn in matplotlib with a deterministic label-placement
  routine; the `adjustText` dependency is dropped.
- Figures are exported as PDF, 600 dpi PNG and 300 dpi TIFF with TrueType
  embedding (`pdf.fonttype = 42`).
- The pipeline reads the Zenodo archive instead of intermediate files.

## [3.1.0] - 2026-08-30

First archived release of the Round-1 analysis (scripts 01-07, 0A, 0B).
