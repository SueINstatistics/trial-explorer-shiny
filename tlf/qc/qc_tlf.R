# independent QC (double programming) of the key numbers in the TLFs
# written separately from the production programs: base R only, no rtables/tern, own derivations.
# compares against the numbers stored in the production table objects and writes a QC report.
library(haven)

arm_lv <- c("Placebo", "Xanomeline Low Dose", "Xanomeline High Dose")
rd <- function(x) { d <- as.data.frame(zap_formats(read_xpt(file.path("data", paste0(x, ".xpt"))))); d }
adsl <- rd("adsl"); adae <- rd("adae"); adqs <- rd("adqsadas")

# pull a numeric cell out of a production table: row matched on row_name or label, column by name
cell <- function(id, row, col, which = 1) {
  res <- rtables::as_result_df(readRDS(file.path("tlf/output", paste0(id, ".rds"))))
  hit <- which(res$row_name == row | res$label_name == row)
  if (!length(hit)) return(NA_real_)
  v <- unlist(res[[col]][hit[1]])
  as.numeric(v[which])
}

checks <- list()
add <- function(table, item, col, qc, prod, tol = 1e-6) {
  checks[[length(checks) + 1]] <<- data.frame(
    table, item, column = col, qc = qc, production = prod,
    match = !is.na(prod) && abs(qc - prod) <= tol
  )
}

# ---- 14-1.01 populations ----
for (a in arm_lv) {
  s <- adsl[adsl$TRT01P == a, ]
  add("t_14_1_01", "Safety (n)", a, sum(s$SAFFL == "Y"), cell("t_14_1_01", "Safety", a))
  add("t_14_1_01", "Efficacy (n)", a, sum(s$EFFFL == "Y"), cell("t_14_1_01", "Efficacy", a))
}

# ---- 14-1.02 demographics ----
for (a in arm_lv) {
  s <- adsl[adsl$TRT01P == a & adsl$ITTFL == "Y", ]
  add("t_14_1_02", "Mean age", a, mean(s$AGE), cell("t_14_1_02", "Mean (SD)", a, 1))
  add("t_14_1_02", "Age <65 (n)", a, sum(s$AGEGR1 == "<65"), cell("t_14_1_02", "<65", a))
}

# ---- 14-3.01 primary ANCOVA (LOCF), each dose vs placebo ----
w24 <- adqs[adqs$EFFFL == "Y" & adqs$PARAMCD == "ACTOT" & adqs$AVISIT == "Week 24" &
            adqs$ANL01FL == "Y", ]
w24$TRTP <- factor(w24$TRTP, levels = arm_lv)
fit <- lm(CHG ~ TRTP + BASE + factor(SITEGR1), data = w24)
cf <- summary(fit)$coefficients
for (a in arm_lv[-1]) {
  nm <- paste0("TRTP", a)
  add("t_14_3_01", "LS mean difference vs placebo", a, cf[nm, 1],
      cell("t_14_3_01", "Difference in Adjusted Means", a), tol = 1e-4)
  add("t_14_3_01", "p-value", a, cf[nm, 4], cell("t_14_3_01", "p-value", a), tol = 1e-4)
}

# ---- 14-5.01 adverse events ----
te <- adae[adae$SAFFL == "Y" & adae$TRTEMFL == "Y", ]
for (a in arm_lv) {
  add("t_14_5_01", "Subjects with >= 1 TEAE", a,
      length(unique(te$USUBJID[te$TRTA == a])),
      cell("t_14_5_01", "Subjects with at least one TEAE", a))
  add("t_14_5_01", "PT application site pruritus (n)", a,
      length(unique(te$USUBJID[te$TRTA == a & te$AEDECOD == "APPLICATION SITE PRURITUS"])),
      cell("t_14_5_01", "APPLICATION SITE PRURITUS", a))
}

qc <- do.call(rbind, checks)
dir.create("tlf/qc", showWarnings = FALSE)
write.csv(qc, "tlf/qc/qc_report.csv", row.names = FALSE)
print(qc, digits = 6)
cat(sprintf("\nQC: %d of %d checks match\n", sum(qc$match), nrow(qc)))
