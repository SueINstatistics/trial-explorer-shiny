# ADSL from SDTM (DM, EX, DS, SV, QS) with admiral
# goal: rebuild the official cdiscpilot01 ADSL and diff it against the PHUSE version (adam/compare.R)
# run from repo root: Rscript adam/adsl.R

library(admiral)
library(dplyr)
library(stringr)
library(haven)

sdtm <- function(x) read_xpt(file.path("sdtm", paste0(x, ".xpt"))) |> convert_blanks_to_na()
dm <- sdtm("dm"); ex <- sdtm("ex"); ds <- sdtm("ds"); sv <- sdtm("sv"); qs <- sdtm("qs")

by_subj <- exprs(STUDYID, USUBJID)

# ---- exposure dates ----
# EXSTDTC / EXENDTC are full dates here, time imputed only so admiral can build *DTM vars
ex_ext <- ex |>
  derive_vars_dtm(dtc = EXSTDTC, new_vars_prefix = "EXST") |>
  derive_vars_dtm(dtc = EXENDTC, new_vars_prefix = "EXEN", time_imputation = "last")

# placebo has EXDOSE = 0, so "took study drug" = dose > 0 OR a placebo record
took_drug <- expr((EXDOSE > 0 | (EXDOSE == 0 & str_detect(EXTRT, "PLACEBO"))))

# last exposure record per subject: is its end date missing?
ex_last <- ex_ext |>
  filter(!!took_drug) |>
  group_by(STUDYID, USUBJID) |>
  slice_max(EXSTDTM, n = 1, with_ties = FALSE) |>
  ungroup() |>
  transmute(STUDYID, USUBJID, LASTEX_OPEN = is.na(EXENDTC))

# ---- disposition ----
ds_end <- ds |> filter(DSCAT == "DISPOSITION EVENT", DSDECOD != "SCREEN FAILURE")

adsl <- dm |>
  filter(ARMCD != "Scrnfail") |>                     # randomised pts only (254)
  mutate(
    # TRT01A from DM.ACTARM. QC finding: 12 pts randomised to high dose have ACTARM = low dose
    # in DM, but the pilot ADSL sets TRT01A = TRT01P for everyone. kept ACTARM on purpose
    TRT01P = ARM, TRT01A = ACTARM,
    TRT01PN = case_when(ARM == "Placebo" ~ 0, ARM == "Xanomeline Low Dose" ~ 54,
                        ARM == "Xanomeline High Dose" ~ 81),
    TRT01AN = TRT01PN
  ) |>
  # first / last exposure
  derive_vars_merged(
    dataset_add = ex_ext, by_vars = by_subj,
    filter_add = !!took_drug & !is.na(EXSTDTM),
    new_vars = exprs(TRTSDTM = EXSTDTM),
    order = exprs(EXSTDTM, EXSEQ), mode = "first"
  ) |>
  derive_vars_merged(
    dataset_add = ex_ext, by_vars = by_subj,
    filter_add = !!took_drug & !is.na(EXENDTM),
    new_vars = exprs(TRTEDTM = EXENDTM),
    order = exprs(EXENDTM, EXSEQ), mode = "last"
  ) |>
  derive_vars_dtm_to_dt(source_vars = exprs(TRTSDTM, TRTEDTM)) |>
  # QC finding: when the last exposure record has no end date, the pilot ADSL uses the
  # end of study date (RFENDTC) as TRTEDT, otherwise we'd stop at an earlier record
  left_join(ex_last, by = c("STUDYID", "USUBJID")) |>
  mutate(TRTEDT = if_else(LASTEX_OPEN %in% TRUE, as.Date(RFENDTC), TRTEDT)) |>
  select(-LASTEX_OPEN) |>
  derive_var_trtdurd() |>                             # TRTDURD = TRTEDT - TRTSDT + 1
  # end of study status
  derive_vars_merged(
    dataset_add = ds_end, by_vars = by_subj,
    new_vars = exprs(DCDECOD = DSDECOD)
  ) |>
  mutate(
    DISCONFL = if_else(DCDECOD != "COMPLETED", "Y", NA_character_),
    DSRAEFL  = if_else(DCDECOD == "ADVERSE EVENT", "Y", NA_character_)
  ) |>
  # population flags
  mutate(ITTFL = "Y") |>
  derive_var_merged_exist_flag(
    dataset_add = ex, by_vars = by_subj, new_var = SAFFL,
    condition = !!took_drug, false_value = "N", missing_value = "N"
  ) |>
  # completers: has the scheduled visit (SV) for that week
  derive_var_merged_exist_flag(dataset_add = sv, by_vars = by_subj, new_var = COMP8FL,
                               condition = VISITNUM == 8, false_value = "N", missing_value = "N") |>
  derive_var_merged_exist_flag(dataset_add = sv, by_vars = by_subj, new_var = COMP16FL,
                               condition = VISITNUM == 10, false_value = "N", missing_value = "N") |>
  derive_var_merged_exist_flag(dataset_add = sv, by_vars = by_subj, new_var = COMP24FL,
                               condition = VISITNUM == 12, false_value = "N", missing_value = "N") |>
  # demographics
  mutate(
    AGEGR1 = case_when(AGE < 65 ~ "<65", AGE <= 80 ~ "65-80", AGE > 80 ~ ">80"),
    AGEGR1N = case_when(AGEGR1 == "<65" ~ 1, AGEGR1 == "65-80" ~ 2, AGEGR1 == ">80" ~ 3)
  )

# EFFFL: safety pop + baseline and >= 1 post-baseline ADAS-Cog total AND CIBIC+
# (as in the pilot SAP). baseline = VISITNUM 3
has_post <- function(cat_pattern, testcd) {
  qs |>
    filter(str_detect(QSCAT, cat_pattern), QSTESTCD == testcd, !is.na(QSSTRESN), VISITNUM > 3) |>
    distinct(STUDYID, USUBJID)
}
eff_ids <- inner_join(has_post("ALZHEIMER", "ACTOT"), has_post("CIBIC", "CIBIC"),
                      by = c("STUDYID", "USUBJID"))
adsl <- adsl |>
  mutate(EFFFL = if_else(SAFFL == "Y" & USUBJID %in% eff_ids$USUBJID, "Y", "N"))

# SITEGR1: pool sites with < 3 pts in any arm into "900"
small_sites <- adsl |>
  count(SITEID, TRT01P) |>
  tidyr::complete(SITEID, TRT01P, fill = list(n = 0)) |>
  group_by(SITEID) |>
  summarise(pool = any(n < 3), .groups = "drop")
adsl <- adsl |>
  left_join(small_sites, by = "SITEID") |>
  mutate(SITEGR1 = if_else(pool, "900", SITEID)) |>
  select(-pool)

adsl <- adsl |>
  select(STUDYID, USUBJID, SUBJID, SITEID, SITEGR1, ARM, TRT01P, TRT01PN, TRT01A, TRT01AN,
         TRTSDT, TRTEDT, TRTDURD, AGE, AGEGR1, AGEGR1N, AGEU, RACE, SEX, ETHNIC,
         ITTFL, SAFFL, EFFFL, COMP8FL, COMP16FL, COMP24FL, DISCONFL, DSRAEFL, DCDECOD,
         RFSTDTC, RFENDTC)

dir.create("adam/out", showWarnings = FALSE)
saveRDS(adsl, "adam/out/adsl.rds")
cat("adsl:", nrow(adsl), "rows\n")
