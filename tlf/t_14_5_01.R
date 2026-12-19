# Table 14-5.01  Treatment-emergent adverse events by system organ class and preferred term
# counted by subject (a subject counts once per SOC and once per PT), safety population
source("tlf/setup.R")

# ADAE isnt rederived in adam/ yet, so its TRTA is the PHUSE one (= planned arm for everyone).
# N per arm has to come from the same ADSL, otherwise the 12 pts whose TRT01A differs in my
# ADSL would be counted in one column but have their AEs in another
adsl_saf <- read_xpt("data/adsl.xpt") |> zap_formats() |> as.data.frame() |>
  filter(SAFFL == "Y") |> mutate(TRTA = factor(TRT01A, levels = arm_lv))
adae <- read_adam("adae") |>
  filter(SAFFL == "Y", TRTEMFL == "Y") |>
  mutate(TRTA = factor(TRTA, levels = arm_lv),
         AEBODSYS = factor(AEBODSYS), AEDECOD = factor(AEDECOD))

lyt <- basic_table(
  title = "Table 14-5.01  Incidence of Treatment-Emergent Adverse Events by SOC and PT",
  subtitles = "Safety population",
  main_footer = c("Subjects are counted once per SOC and once per PT. Percentages use N per arm.",
                  "Sorted by decreasing frequency in the total column.",
                  src_footer("t_14_5_01", "ADAE, ADSL"))
) |>
  add_colcounts() |>
  split_cols_by("TRTA") |>
  add_overall_col("Total") |>
  analyze_num_patients(
    vars = "USUBJID", .stats = c("unique", "nonunique"),
    .labels = c(unique = "Subjects with at least one TEAE", nonunique = "Total number of TEAEs")
  ) |>
  split_rows_by("AEBODSYS", child_labels = "visible", nested = FALSE,
                split_fun = drop_split_levels, label_pos = "topleft",
                split_label = "System organ class") |>
  summarize_num_patients(var = "USUBJID", .stats = "unique",
                         .labels = c(unique = "Subjects with at least one TEAE")) |>
  count_occurrences(vars = "AEDECOD", .indent_mods = -1L) |>
  append_topleft("  Preferred term")

t_14_5_01 <- build_table(lyt, adae, alt_counts_df = adsl_saf) |>
  prune_table() |>
  sort_at_path(path = "AEBODSYS", scorefun = cont_n_allcols) |>
  sort_at_path(path = c("AEBODSYS", "*", "AEDECOD"), scorefun = score_occurrences)

save_tlf(t_14_5_01, "t_14_5_01")
