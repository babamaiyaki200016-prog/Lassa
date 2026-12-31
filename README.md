# Lassa fever SEIR, Nigeria 2026: v6 revision (weeks 1-50)
- data/ncdc_weekly_2026.csv: weeks 1-30 (situation reports). data/ncdc_weekly_2026_wk1_50.csv: weeks 1-50, current-week counts from each NCDC situation report (primary series; weeks 31-50 sum to 277), plus the revised counts read from the week-50 epidemic curve (sum 293, +/-1) and the increase in cumulative cases (294) for sensitivity. data/ncdc_sitreps_wk25_50/: the downloaded reports (r01 = week 50 ... r26 = week 25).
- scripts/14_refit50.R: validation of the 30-week fit, Model A refit, alternative models, E0 profile, sigma/gamma/seed/rho sensitivity (its bootstrap/projection sections were stopped; not used in the paper).
- scripts/15_spillover_model.R: Model B (spillover), validation, profiles, bootstrap, scenarios (used for Tables 1-2, Figures 1-3).
- scripts/12_revision_analyses.R: earlier 30-week alternative-model run (stopped; not used). 13_oos_check.R: first out-of-sample check.
- Run from the bundle root after copying scripts/01_model.R from the original bundle (lassa-seir-nigeria-2026); scripts expect data/ and output/fit_point.rds from the 30-week analysis.

All analyses are in R (deSolve, parallel, ggplot2, patchwork). Figures are in figures/.

## Reporting-fraction analysis (added after review comments)
- data/ncdc_suspected_weekly_2026.csv: weekly suspected, confirmed, probable cases and deaths, weeks 1-50, from the current-week table of each NCDC situation report (weeks 1-24 reports in data/ncdc_sitreps_wk01_24/, weeks 25-50 in data/ncdc_sitreps_wk25_50/).
- scripts/18_reporting_fraction.R: testing effort and test positivity, and a time-varying reporting fraction rho_t = rho * (suspected_t / mean suspected)^theta in Model A (weeks 1-30 fit and weeks 31-50 forecast) and Model B (weeks 1-50). Outputs: output50/reporting_*.csv and reporting_log.txt.
