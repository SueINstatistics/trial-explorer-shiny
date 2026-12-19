# Table 14-1.01  Summary of populations
source("tlf/setup.R")

pop <- adsl |>
  mutate(across(c(ITTFL, SAFFL, EFFFL, COMP24FL), ~ factor(.x == "Y", levels = c(TRUE, FALSE),
                                                           labels = c("Y", "N"))))

lyt <- basic_table(
  title = "Table 14-1.01  Summary of Populations",
  subtitles = "All randomized subjects",
  main_footer = c("ITT: all randomized. Safety: received any study drug.",
                  "Efficacy: safety population with baseline and >= 1 post-baseline ADAS-Cog and CIBIC+.",
                  src_footer("t_14_1_01", "ADSL"))
) |>
  add_colcounts() |>
  split_cols_by("TRT01P") |>
  add_overall_col("Total") |>
  # one count_values per population so each row gets its own label
  count_values("ITTFL", values = "Y", .labels = c(count_fraction = "Intent-to-treat"),
               table_names = "itt") |>
  count_values("SAFFL", values = "Y", .labels = c(count_fraction = "Safety"),
               table_names = "saf") |>
  count_values("EFFFL", values = "Y", .labels = c(count_fraction = "Efficacy"),
               table_names = "eff") |>
  count_values("COMP24FL", values = "Y", .labels = c(count_fraction = "Completers of week 24"),
               table_names = "comp24")

t_14_1_01 <- build_table(lyt, pop)
save_tlf(t_14_1_01, "t_14_1_01")
