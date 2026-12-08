# Trial Explorer: interactive Shiny dashboard for clinical trial data

**Live app: https://sueinstatistics.github.io/trial-explorer-shiny/** (runs in your browser with shinylive; the first load takes a little while)

A small Shiny app for exploring a phase 2 trial in ADaM format: demographics, disposition, adverse events, time-to-event, and a missing-data sensitivity analysis for the primary efficacy endpoint.

Data: the **CDISC SDTM/ADaM pilot** study (xanomeline transdermal patch vs placebo in mild to moderate Alzheimer's disease, 254 subjects in the safety population). The xpt files come from the [PHUSE scripts repo](https://github.com/phuse-org/phuse-scripts/tree/master/data/adam/cdiscpilot01). This is a public test dataset, not real patient data.

## What's in it

**Overview**: value boxes, a demographics table laid out like a TLF (downloadable as CSV), age by arm (violin + points), and disposition as a 100% stacked bar.

![](screenshots/overview.png)

**Adverse events** (treatment-emergent, safety pop):
- butterfly plot of the top N preferred terms, placebo vs the chosen xanomeline arm
- volcano plot: risk difference vs -log10 Fisher p for each PT, bubble size = number of subjects, hover for details. A checkbox switches the y axis to Benjamini-Hochberg q values.
- heatmap of % subjects by system organ class x arm
- the full PT comparison table (counts, %, risk difference, p and q) as a CSV download

The severity filter has two modes. "Worst per subject" counts each subject once per PT at their most severe grade, the usual TLF convention. "Any event" keeps every event recorded at that grade, so a subject can appear under both MILD and SEVERE.

![](screenshots/adverse_events.png)

**Time to event**: KM curves for time to first dermatologic event (ADTTE, `PARAMCD == "TTDE"`) with censoring ticks, an optional CI and a number-at-risk table, plus N / events / median / Cox HR vs placebo and the log-rank p.

![](screenshots/time_to_event.png)

Both xanomeline doses have ~4-5x the hazard of a dermatologic AE vs placebo. That fits the AE tab, where application site pruritus/erythema dominate.

**Missing data**: ADAS-Cog (11) change from baseline at week 24 (ADQSADAS). The original analysis used LOCF, but only 55-60% of xanomeline pts had a week 24 score vs 82% on placebo, mostly because of those skin AEs. So the page re-runs the primary comparison a few ways:
- MMRM under MAR (unstructured covariance, `nlme::gls`)
- multiple imputation under MAR and the reference-based options from ICH E9(R1) discussions: jump to reference, copy reference, copy increments in reference
- a tipping-point grid: shift the imputed week 24 values on each arm by delta and see where p crosses 0.05, with a one-line plain English read-out

![](screenshots/missing_data.png)

The answer doesnt really move. Every method gives a small, non-significant difference (about -0.2 to -1 point, p > 0.2), and the drug arms would need their dropouts to have done ~3-4 points better than MAR predicts before anything turns significant. The reference-based methods pull the estimate toward zero, as you'd expect.

rbmi/mmrm arent available in webR, so `scripts/missing_data.R` is a small hand-rolled version (approx bayesian draws from the MMRM + conditional normal imputation + Rubin's rules). It runs once in `prep_data.R` (~40 s) and the app just shows the saved results, so the sidebar filters dont apply to this tab.

## Run it

```r
install.packages(c("shiny", "bslib", "plotly", "DT", "dplyr", "tidyr", "survival", "haven"))
# data/adam.rds is created from the xpt files on first run (scripts/prep_data.R)
shiny::runApp()
```

The xpt files are small enough to keep in `data/`. If they're missing, download `adsl.xpt`, `adae.xpt`, `adtte.xpt` and `adqsadas.xpt` from the PHUSE link above.

```
app.R                ui + server
R/helpers.R          demographics table, AE comparison (risk diff, Fisher, BH), severity filter, KM helpers
scripts/prep_data.R  xpt -> rds, flags (SAFFL, TRTEMFL), recoding, runs the missing data analysis
scripts/missing_data.R  MMRM, reference-based MI, tipping point grid
tests/smoke.R        runs every output through shiny::testServer (GitHub Actions on each push)
```

`prep_data.R` lives outside `R/` because Shiny sources every file in `R/` when the app starts.

## Notes

- AE incidence counts each subject once per PT (or SOC), denominators = filtered safety pop N per arm.
- BH q values control the false discovery rate across PTs within one comparison. The volcano plot is still for screening, not inference.
- The Google font (Inter) needs internet. Offline it just falls back to the system font.
- The MMRM uses residual df, not Kenward-Roger, so its CIs are a touch narrow.
- Ideas: a patient-level swimmer plot, lab shift tables from ADLBC, and a TLF-style table page.

## License

MIT, see `LICENSE`.
