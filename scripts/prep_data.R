# read the CDISC pilot ADaM xpts (phuse-scripts repo) and save small rds files for the app
# run once from the repo root: Rscript scripts/prep_data.R
# (kept outside R/ because shiny auto-sources every file in R/ at startup)
library(haven)
library(dplyr)

arm_lv <- c("Placebo", "Xanomeline Low Dose", "Xanomeline High Dose")

adsl <- read_xpt("data/adsl.xpt") %>%
  filter(SAFFL == "Y") %>%
  mutate(TRT01A = factor(TRT01A, levels = arm_lv),
         AGEGR1 = factor(AGEGR1, levels = c("<65", "65-80", ">80")),
         DCDECOD = tools::toTitleCase(tolower(DCDECOD)),
         RACE = tools::toTitleCase(tolower(RACE))) %>%
  zap_labels() %>% zap_formats()

adae <- read_xpt("data/adae.xpt") %>%
  filter(SAFFL == "Y", TRTEMFL == "Y") %>%      # treatment-emergent only
  mutate(TRTA = factor(TRTA, levels = arm_lv),
         AEDECOD = tools::toTitleCase(tolower(AEDECOD)),
         AEBODSYS = tools::toTitleCase(tolower(AEBODSYS))) %>%
  select(USUBJID, TRTA, AEBODSYS, AEDECOD, AESEV, AESER, AEREL, ASTDY, ADURN) %>%
  zap_labels()

adtte <- read_xpt("data/adtte.xpt") %>%
  filter(PARAMCD == "TTDE") %>%
  mutate(TRTA = factor(TRTA, levels = arm_lv)) %>%
  select(USUBJID, TRTA, AVAL, CNSR, EVNTDESC, SEX, AGEGR1, RACE) %>%
  zap_labels()

# quick checks
stopifnot(all(adae$USUBJID %in% adsl$USUBJID))
cat("adsl", nrow(adsl), "| adae", nrow(adae), "| adtte", nrow(adtte), "\n")

# ---- ADAS-Cog missing data bits (takes ~1-2 min, MI is slow-ish) ----
source("R/helpers.R")          # short_arm
source("scripts/missing_data.R")
adqs <- zap_labels(read_xpt("data/adqsadas.xpt"))
d <- adas_long(adqs, arm_lv)
fit <- fit_mmrm(d)

# who is observed when, and the mean trajectory split by last visit seen
d$last <- ave(ifelse(is.na(d$CHG), 0L, as.integer(d$AVISIT)), d$USUBJID, FUN = max)
d$pattern <- factor(c("Wk 8 only", "Through wk 16", "Completed wk 24")[pmax(d$last, 1)],
                    levels = c("Wk 8 only", "Through wk 16", "Completed wk 24"))
traj <- aggregate(CHG ~ TRTP + pattern + AVISIT, d, function(x) c(m = mean(x), n = length(x)))
traj <- do.call(data.frame, traj)
names(traj)[4:5] <- c("mean", "n")
n_obs <- as.data.frame.matrix(table(d$AVISIT[!is.na(d$CHG)], d$TRTP[!is.na(d$CHG)]))
n_rand <- table(d$TRTP[d$AVISIT == "Week 8"])

locf <- adas_locf24(adqs, arm_lv)
res <- list(
  LOCF = cbind(ancova24(locf, arm_lv), method = "LOCF (CSR)"),
  MMRM = cbind(mmrm_wk24(fit, arm_lv), method = "MMRM (MAR)")
)
imps <- list()
for (m in c("MAR", "J2R", "CR", "CIR")) {
  imps[[m]] <- impute_m(d, fit, arm_lv, m, M = 100, seed = 2024)   # 100 so MC error is small vs the SEs
  res[[m]] <- cbind(pool_imps(imps[[m]], arm_lv), method = paste0("MI ", m))
}
# LOCF row needs CI + p too
r <- res$LOCF
r$lo <- r$est - qt(.975, r$df) * r$se; r$hi <- r$est + qt(.975, r$df) * r$se
r$p <- 2 * pt(-abs(r$est / r$se), r$df)
res$LOCF <- r[, c("arm", "est", "se", "lo", "hi", "p", "method")]
est <- do.call(rbind, lapply(res, function(x) x[, c("arm", "est", "se", "lo", "hi", "p", "method")]))
rownames(est) <- NULL

tg <- tipping_grid(imps$MAR, arm_lv)
mar <- res$MAR
tip_txt <- sapply(arm_lv[-1], function(a) tipping_text(tg, a, mar[mar$arm == a, ]))

adas <- list(n_obs = n_obs, n_rand = c(n_rand), n_locf = table(locf$TRTP, locf$DTYPE == "LOCF"),
             traj = traj, est = est, tipping = tg, tip_txt = tip_txt,
             sigma = mmrm_sigma(fit))
cat("adas: ", length(unique(d$USUBJID)), "pts\n")
print(est[, c("method", "arm", "est", "p")], digits = 3)

saveRDS(list(adsl = adsl, adae = adae, adtte = adtte, adas = adas), "data/adam.rds")
