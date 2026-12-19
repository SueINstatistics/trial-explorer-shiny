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

rbmi/mmrm arent available in webR, so `scripts/missing_data.R` is a small hand-rolled version of the Carpenter, Roger & Kenward (2013) approach: approx bayesian draws from the MMRM, conditional normal imputation, 100 imputations, Rubin's rules with Barnard-Rubin df. It runs once in `prep_data.R` (~1.5 min) and the app just shows the saved results, so the sidebar filters dont apply to this tab. It has been checked against mmrm and rbmi, see [below](#checking-the-hand-rolled-missing-data-code-against-mmrm-and-rbmi).

A few things to know:
- The LOCF row reproduces the pilot's primary pairwise ANCOVA (baseline + pooled site + treatment). The CSR also tested dose response and ran a supportive repeated-measures model, those arent repeated here.
- 27 pts miss week 16 but come back at week 24. Those intermittent gaps are imputed under MAR in every scenario, only post-dropout visits get the J2R/CR/CIR treatment.
- Rubin's variance is known to overstate the repeated-sampling variance for reference-based MI (Seaman et al. 2014, Bartlett 2023), so the J2R/CR/CIR CIs are on the wide side (by how much: see the jackknife check below).
- The tipping grid shifts both xanomeline arms by the same delta. Each comparison mostly depends on its own arm, but the shared residual variance means the other arm's shift moves the SE a little.

## SDTM -> ADaM -> TLF (statistical programming side)

The app reads the PHUSE ADaM files. To practice the programmer workflow I also rebuilt the two datasets the primary analysis needs from SDTM, then made the CSR tables from my own ADaM, with QC at each step. Everything runs in GitHub Actions on push and the logs get committed back, so you can read them without opening the Actions page.

| Step | Code | QC | Result |
|---|---|---|---|
| SDTM (DM, EX, DS, SV, QS) -> ADSL, ADQSADAS | `adam/` with admiral | `diffdf` against the PHUSE ADaM ([log](adam/qc/qc_log.txt)) | ADQSADAS: all 12,103 analysis records identical. ADSL: 1 variable differs on purpose (below) |
| ADaM -> Tables 14-1.01, 14-1.02, 14-3.01, 14-5.01 | `tlf/` with rtables/tern | independent base R double programming, reads the PHUSE ADaM ([report](tlf/qc/qc_report.csv)) | 22/22 checks match |

The LOCF ANCOVA in Table 14-3.01 gives -0.47 (p = 0.569) for low dose and -1.01 (p = 0.233) for high dose vs placebo, same as the original analysis.

Things the first QC runs caught, i.e. rules the pilot ADaM uses that I only found by diffing:
- **LOCF value**: the carried value is the *analysis* value of the previous window (record closest to target day), not the last measurement. 01-701-1294 has week 8 = 14 on day 60 and a week 12 visit = 6 on day 83, both in the week 8 window. Week 16 LOCF = 14, but ADY = 83. LOCF is only done for the total score.
- **TRTEDT**: if the last EX record has no end date, the treatment end date is RFENDTC (6 pts).
- **Baseline flag** is set even when the item score is missing; CHG is blank on baseline rows.
- **Blank vs NA**: xpt has no NA for character vars, so `""` in the PHUSE files = `NA` in mine. Handled in `compare.R`, not a real difference.

The one difference I kept: **TRT01A** for 12 pts. They were randomised to high dose, but DM.ACTARM says low dose. The pilot ADSL sets TRT01A = TRT01P for everyone; I took ACTARM. Which one is right depends on how the SAP defines actual treatment, so its documented in `adam/adsl.R` rather than forced to match. ADAE isnt rederived yet, so the AE table takes its N per arm from the PHUSE ADSL to stay consistent with ADAE.

Also found while doing this: 37 week 24 ADAS-Cog records come from a `RETRIEVAL` visit, all after treatment ended (30 of them AE dropouts). So some discontinued pts *were* followed up, and those values sit in the week 24 window that the MMRM uses. A retrieved-dropout analysis is on the list.

## Checking the hand-rolled missing data code against mmrm and rbmi

After the first LinkedIn post, Adrian Olszewski suggested checking the hand-rolled version against the proper pharmaverse tools. `validation/validate_missing_data.R` runs the same data and the same model through both and compares them against tolerances written in the script *before* it was run. It runs in GitHub Actions ([log](validation/out/validation_log.txt), [comparison](validation/out/comparison.csv)).

| | Hand-rolled | Package | Tolerance | Result |
|---|---|---|---|---|
| MMRM | `nlme::gls`, corSymm + varIdent | `mmrm`, `us()` | est 0.001, SE 1% | same REML fit: est diff ~1e-6, SE ratio 1.000, same covariance matrix |
| MI MAR / J2R / CR / CIR | normal + Wishart parameter draws, M = 100 | `rbmi::method_approxbayes`, M = 100 | est 0.2, SE 10%, same side of p = 0.05 | max est diff 0.13 (J2R high dose), SE ratio 0.93-1.04 |

10 of 10 comparisons pass (mmrm 0.3.19, rbmi 1.7.1). The MI tolerance is looser on purpose: the two draw the parameters differently (normal + Wishart vs bootstrap refits), so only Monte Carlo noise is expected to separate them. Kenward-Roger is reported too (p = 0.557 / 0.437 vs 0.559 / 0.438 with residual df), it doesnt change anything at this sample size.

The same script also runs rbmi's conditional mean imputation with jackknife SEs (Wolbers et al. 2022), which gives the repeated-sampling variance instead of Rubin's:

| Jackknife SE / Rubin SE | Low dose | High dose |
|---|---|---|
| MAR | 1.05 | 0.97 |
| J2R | 0.68 | 0.53 |
| CR | 0.81 | 0.70 |
| CIR | 0.86 | 0.75 |

So under MAR the two agree, and for the reference-based methods Rubin's rules give SEs up to about 2x the jackknife ones, as Seaman et al. (2014) and Bartlett (2023) describe. Even with the narrower SEs nothing turns significant (smallest p = 0.39, J2R high dose). Which variance is the "right" one for reference-based MI is still argued about: Cro et al. (2019) make the case that Rubin's keeps the information loss from missing data consistent with the MAR analysis (information anchoring), and Cro et al. (2024) point out that with the jackknife the SE gets *smaller* the more data are missing, because J2R effectively sets the treatment effect to zero for dropouts. The app keeps Rubin's and this table shows the other view.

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
adam/                SDTM -> ADSL, ADQSADAS (admiral) + compare.R (diffdf vs PHUSE)
tlf/                 CSR tables (rtables/tern), run_all.R, qc/qc_tlf.R double programming
```

`prep_data.R` lives outside `R/` because Shiny sources every file in `R/` when the app starts.

## Notes

- AE incidence counts each subject once per PT (or SOC), denominators = filtered safety pop N per arm.
- BH q values control the false discovery rate across PTs within one comparison. The volcano plot is still for screening, not inference.
- The Google font (Inter) needs internet. Offline it just falls back to the system font.
- The MMRM uses residual df, not Kenward-Roger (Kenward & Roger 1997), so its CIs are a touch narrow.
- Ideas: a patient-level swimmer plot, lab shift tables from ADLBC, rederiving ADAE, and a retrieved-dropout analysis.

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
- Wolbers M, Noci A, Delmar P, Gower-Page C, Yiu S, Bartlett JW. Standard and reference-based conditional mean imputation. *Pharm Stat* 2022;21(6):1246-1257. [doi:10.1002/pst.2234](https://doi.org/10.1002/pst.2234)
- Cro S, Carpenter JR, Kenward MG. Information-anchored sensitivity analysis: theory and application. *J R Stat Soc A* 2019;182(2):623-645. [doi:10.1111/rssa.12423](https://doi.org/10.1111/rssa.12423)
- Cro S, Morris TP, Roger JH, Carpenter JR. Comments on 'Standard and reference-based conditional mean imputation': regulators and trial statisticians be aware! *Pharm Stat* 2024;23(5).
- Gower-Page C, Noci A, Wolbers M. rbmi: a R package for standard and reference-based multiple imputation methods. *JOSS* 2022;7(74):4251. [doi:10.21105/joss.04251](https://doi.org/10.21105/joss.04251) (the proper tool for this, use it if you can install it)

Data
- CDISC SDTM/ADaM Pilot Project (cdiscpilot01), via [PHUSE scripts](https://github.com/phuse-org/phuse-scripts/tree/master/data/adam/cdiscpilot01).

## License

MIT, see `LICENSE`.
