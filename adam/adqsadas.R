# ADQSADAS (ADAS-Cog items + total, BDS) from SDTM QS with admiral
# visit windows, baseline, CHG, analysis flag (ANL01FL) and LOCF records (DTYPE = "LOCF")
# run after adam/adsl.R

library(admiral)
library(dplyr)
library(haven)

qs   <- read_xpt("sdtm/qs.xpt") |> convert_blanks_to_na()
adsl <- readRDS("adam/out/adsl.rds")

by_subj  <- exprs(STUDYID, USUBJID)
by_param <- exprs(STUDYID, USUBJID, PARAMCD)

# analysis visit windows (study day relative to first dose), same as the pilot ADaM:
#   Baseline <= 1 | Week 8: 2-84 (target 56) | Week 16: 85-140 (112) | Week 24: > 140 (168)
windows <- tibble::tribble(
  ~AVISIT,    ~AVISITN, ~AWLO, ~AWHI, ~AWTARGET,
  "Baseline",  0,        -Inf,   1,     1,
  "Week 8",    8,           2,  84,    56,
  "Week 16",  16,          85, 140,   112,
  "Week 24",  24,         141, Inf,   168
)

adqs <- qs |>
  filter(QSCAT == "ALZHEIMER'S DISEASE ASSESSMENT SCALE") |>
  derive_vars_merged(
    dataset_add = adsl, by_vars = by_subj,
    new_vars = exprs(TRTSDT, TRTEDT, TRTP = TRT01P, TRTPN = TRT01PN, SITEID, SITEGR1,
                     AGE, AGEGR1, AGEGR1N, RACE, SEX, ITTFL, EFFFL, COMP24FL)
  ) |>
  mutate(PARAMCD = QSTESTCD, PARAM = QSTEST, AVAL = QSSTRESN) |>
  derive_vars_dt(new_vars_prefix = "A", dtc = QSDTC) |>
  derive_vars_dy(reference_date = TRTSDT, source_vars = exprs(ADT)) |>
  # assign analysis visit by window
  cross_join(windows) |>
  filter(ADY >= AWLO, ADY <= AWHI) |>
  mutate(AWTDIFF = abs(ADY - AWTARGET))

# baseline flag: last non-missing value on or before day 1
adqs <- adqs |>
  restrict_derivation(
    derivation = derive_var_extreme_flag,
    args = params(by_vars = by_param, order = exprs(ADT, QSSEQ), new_var = ABLFL, mode = "last"),
    filter = ADY <= 1   # pilot flags baseline even when the item score is missing
  ) |>
  derive_var_base(by_vars = by_param, source_var = AVAL, new_var = BASE) |>
  derive_var_chg() |>
  derive_var_pchg() |>
  # change is only defined after baseline (pilot ADaM leaves it blank on baseline rows)
  mutate(CHG = if_else(AVISITN > 0, CHG, NA_real_), PCHG = if_else(AVISITN > 0, PCHG, NA_real_))

# analysis flag: one record per subject x param x visit, closest to target day
# (ties -> earlier day). this is the rule that de-duplicates the 2 double week 8 visits.
# records with a missing item score still count (that's what the pilot ADaM does)
adqs <- adqs |>
  derive_var_extreme_flag(
    by_vars = exprs(STUDYID, USUBJID, PARAMCD, AVISITN),
    order = exprs(AWTDIFF, ADY, QSSEQ), new_var = ANL01FL, mode = "first"
  )

# LOCF (total score only, like the original analysis): every subject with a baseline gets
# weeks 8/16/24. QC finding: the pilot carries the ANALYSIS value of the last window
# (ANL01FL record), but keeps ADY of the last visit. e.g. 01-701-1294 week 8 = 14 (day 60),
# week 12 on day 83 = 6 -> week 16 LOCF is 14 with ADY 83
expected <- adqs |>
  filter(PARAMCD == "ACTOT", ABLFL == "Y") |>
  distinct(STUDYID, USUBJID, PARAMCD, PARAM) |>
  cross_join(filter(windows, AVISITN > 0) |> select(AVISIT, AVISITN))

locf <- adqs |>
  filter(PARAMCD == "ACTOT", !is.na(AVAL)) |>
  derive_locf_records(
    dataset_ref = expected,
    by_vars = by_param,
    analysis_var = AVAL,
    order = exprs(AVISITN, ADY),
    keep_vars = exprs(TRTP, TRTPN, SITEID, SITEGR1, AGE, AGEGR1, AGEGR1N, RACE, SEX,
                      ITTFL, EFFFL, COMP24FL, TRTSDT, TRTEDT, BASE, ADT, ADY)
  ) |>
  filter(DTYPE == "LOCF")

# swap in the last analysis value before each LOCF visit
anl_last <- adqs |>
  filter(PARAMCD == "ACTOT", ANL01FL == "Y", !is.na(AVAL)) |>
  select(USUBJID, PARAMCD, SRCN = AVISITN, ANLVAL = AVAL)
locf <- locf |>
  left_join(anl_last, by = c("USUBJID", "PARAMCD"), relationship = "many-to-many") |>
  filter(SRCN < AVISITN) |>
  group_by(USUBJID, PARAMCD, AVISITN) |>
  slice_max(SRCN, n = 1) |>
  ungroup() |>
  mutate(AVAL = ANLVAL, CHG = AVAL - BASE, PCHG = 100 * CHG / BASE, ANL01FL = "Y") |>
  select(-SRCN, -ANLVAL)

adqsadas <- bind_rows(adqs, locf) |>
  arrange(USUBJID, PARAMCD, AVISITN, ADY) |>
  select(STUDYID, USUBJID, SITEID, SITEGR1, TRTSDT, TRTEDT, TRTP, TRTPN, AGE, AGEGR1, AGEGR1N,
         RACE, SEX, ITTFL, EFFFL, COMP24FL, AVISIT, AVISITN, VISIT, VISITNUM, ADY, ADT,
         PARAM, PARAMCD, AVAL, BASE, CHG, PCHG, ABLFL, ANL01FL, DTYPE,
         AWTARGET, AWTDIFF, AWLO, AWHI, QSSEQ)

saveRDS(adqsadas, "adam/out/adqsadas.rds")
cat("adqsadas:", nrow(adqsadas), "rows,", sum(adqsadas$DTYPE == "LOCF", na.rm = TRUE), "LOCF\n")
