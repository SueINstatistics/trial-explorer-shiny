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

rbmi/mmrm arent available in webR, so `scripts/missing_data.R` is a small hand-rolled version of the Carpenter, Roger & Kenward (2013) approach: approx bayesian draws from the MMRM, conditional normal imputation, 100 imputations, Rubin's rules with Barnard-Rubin df. It runs once in `prep_data.R` (~1.5 min) and the app just shows the saved results, so the sidebar filters dont apply to this tab.

A few things to know:
- The LOCF row reproduces the pilot's primary pairwise ANCOVA (baseline + pooled site + treatment). The CSR also tested dose response and ran a supportive repeated-measures model, those arent repeated here.
- 27 pts miss week 16 but come back at week 24. Those intermittent gaps are imputed under MAR in every scenario, only post-dropout visits get the J2R/CR/CIR treatment.
- Rubin's variance is known to overstate the repeated-sampling variance for reference-based MI (Seaman et al. 2014, Bartlett 2023), so the J2R/CR/CIR CIs are on the wide side.
- The tipping grid shifts both xanomeline arms by the same delta. Each comparison mostly depends on its own arm, but the shared residual variance means the other arm's shift moves the SE a little.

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
- The MMRM uses residual df, not Kenward-Roger (Kenward & Roger 1997), so its CIs are a touch narrow.
- Ideas: a patient-level swimmer plot, lab shift tables from ADLBC, and a TLF-style table page.

## References

Guidance
- ICH E9(R1) Addendum on estimands and sensitivity analysis in clinical trials (2019). [ich.org](https://database.ich.org/sites/default/files/E9-R1_Step4_Guideline_2019_1203.pdf)
- EMA. Guideline on missing data in confirmatory clinical trials, EMA/CPMP/EWP/1776/99 Rev. 1 (2010). [ema.europa.eu](https://www.ema.europa.eu/en/missing-data-confirmatory-clinical-trials-scientific-guideline)
- National Research Council. *The Prevention and Treatment of Missing Data in Clinical Trials*. National Academies Press (2010). [doi:10.17226/12955](https://doi.org/10.17226/12955)

Methods
- Carpenter JR, Roger JH, Kenward MG. Analysis of longitudinal trials with protocol deviation: a framework for relevant, accessible assumptions, and inference via multiple imputation. *J Biopharm Stat* 2013;23(6):1352-1371. [doi:10.1080/10543406.2013.834911](https://doi.org/10.1080/10543406.2013.834911)
- Seaman SR, White IR, Leacy FP. Comment on Carpenter et al. *J Biopharm Stat* 2014;24(6):1358-1362. [doi:10.1080/10543406.2014.928306](https://doi.org/10.1080/10543406.2014.928306)
- Bartlett JW. Reference-based multiple imputation: what is the right variance and how to estimate it. *Stat Biopharm Res* 2023;15(1):178-186. [doi:10.1080/19466315.2021.1983455](https://doi.org/10.1080/19466315.2021.1983455)
- Cro S, Morris TP, Kenward MG, Carpenter JR. Sensitivity analysis for clinical trials with missing continuous outcome data using controlled multiple imputation: a practical guide. *Stat Med* 2020;39(21):2815-2842. [doi:10.1002/sim.8569](https://doi.org/10.1002/sim.8569)
- Rubin DB. *Multiple Imputation for Nonresponse in Surveys*. Wiley (1987).
- Barnard J, Rubin DB. Small-sample degrees of freedom with multiple imputation. *Biometrika* 1999;86(4):948-955.
- Kenward MG, Roger JH. Small sample inference for fixed effects from restricted maximum likelihood. *Biometrics* 1997;53(3):983-997.
- Gower-Page C, Noci A, Wolbers M. rbmi: a R package for standard and reference-based multiple imputation methods. *JOSS* 2022;7(74):4251. [doi:10.21105/joss.04251](https://doi.org/10.21105/joss.04251) (the proper tool for this, use it if you can install it)

Data
- CDISC SDTM/ADaM Pilot Project (cdiscpilot01), via [PHUSE scripts](https://github.com/phuse-org/phuse-scripts/tree/master/data/adam/cdiscpilot01).

## License

MIT, see `LICENSE`.
