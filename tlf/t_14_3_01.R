# Table 14-3.01  Primary endpoint: ADAS-Cog (11) change from baseline to week 24, LOCF
# ANCOVA with treatment, baseline and pooled site, as in the original analysis.
# xanomeline doses vs placebo, efficacy population.
source("tlf/setup.R")

adqs <- read_adam("adqsadas") |>
  filter(EFFFL == "Y", PARAMCD == "ACTOT", AVISIT == "Week 24", ANL01FL == "Y") |>
  mutate(TRTP = factor(TRTP, levels = arm_lv), SITEGR1 = factor(SITEGR1))

stopifnot(!anyDuplicated(adqs$USUBJID))   # one analysis record per subject

lyt <- basic_table(
  title = "Table 14-3.01  ADAS-Cog (11): Change from Baseline to Week 24 (LOCF)",
  subtitles = "Efficacy population",
  main_footer = c("Missing week 24 values imputed by last observation carried forward (DTYPE = 'LOCF').",
                  "ANCOVA: change ~ treatment + baseline + pooled site. Negative difference favours xanomeline.",
                  src_footer("t_14_3_01", "ADQSADAS"))
) |>
  add_colcounts() |>
  split_cols_by("TRTP", ref_group = "Placebo") |>
  analyze_vars("BASE", var_labels = "Baseline", .stats = c("n", "mean_sd", "median", "range"),
               table_names = "base") |>
  analyze_vars("AVAL", var_labels = "Week 24", .stats = c("n", "mean_sd", "median", "range"),
               table_names = "wk24") |>
  analyze_vars("CHG", var_labels = "Change from baseline", .stats = c("n", "mean_sd", "median", "range"),
               table_names = "chg") |>
  summarize_ancova(
    vars = "CHG",
    variables = list(arm = "TRTP", covariates = c("BASE", "SITEGR1")),
    conf_level = 0.95,
    var_labels = "ANCOVA (adjusted for baseline and pooled site)",
    table_names = "ancova"
  )

t_14_3_01 <- build_table(lyt, adqs)
save_tlf(t_14_3_01, "t_14_3_01")
