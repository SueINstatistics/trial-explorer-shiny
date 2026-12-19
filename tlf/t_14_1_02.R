# Table 14-1.02  Demographic and baseline characteristics (ITT population)
source("tlf/setup.R")

lyt <- basic_table(
  title = "Table 14-1.02  Summary of Demographic and Baseline Characteristics",
  subtitles = "Intent-to-treat population",
  main_footer = c("Continuous: n, mean (SD), median, min-max. Categorical: n (%).",
                  src_footer("t_14_1_02", "ADSL"))
) |>
  add_colcounts() |>
  split_cols_by("TRT01P") |>
  add_overall_col("Total") |>
  analyze_vars(
    vars = c("AGE", "AGEGR1", "SEX", "RACE"),
    var_labels = c("Age (years)", "Age group, n (%)", "Sex, n (%)", "Race, n (%)"),
    .stats = c("n", "mean_sd", "median", "range", "count_fraction")
  )

t_14_1_02 <- build_table(lyt, filter(adsl, ITTFL == "Y"))
save_tlf(t_14_1_02, "t_14_1_02")
