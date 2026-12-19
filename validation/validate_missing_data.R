# validation of the hand-rolled missing data code (scripts/missing_data.R) against
# the pharmaverse packages that do it properly: mmrm (MMRM) and rbmi (reference-based MI)
# promised to Adrian O. after the LinkedIn post. the app cant use these (no webR builds),
# so the q is: does the hand-rolled version give the same answer as the real tools?
#
# same data + same model everywhere:
#   ADAS-Cog (11) CHG, efficacy pop, weeks 8/16/24 (ADQSADAS, observed records only)
#   CHG ~ visit + visit:BASE + visit:TRT + SITEGR1, unstructured covariance
#   analysis per imputed dataset: wk24 ANCOVA  CHG ~ TRT + BASE + SITEGR1
#
# acceptance criteria (set before running, not after looking):
#   MMRM  gls vs mmrm (Satterthwaite, same unadjusted vcov): est within 0.001, SE within 1%
#         KR is reported too but SE is *meant* to differ there (KR inflates the vcov)
#   MI    hand-rolled vs rbmi approx bayes (both M = 100, Rubin + Barnard-Rubin df):
#         est within 0.2 points and SE within 10%. the posterior draws are done differently
#         (normal + wishart vs bootstrap refits) so exact match isnt expected, only MC noise
#   all   same conclusion: p on the same side of 0.05
#
# also run, no hand-rolled counterpart: rbmi conditional mean imputation + jackknife
# (Wolbers et al. 2022). Rubin's rules overstate the variance for J2R/CR/CIR, this gives
# the repeated-sampling SE, so it shows how wide the app's reference-based CIs really are.
#
# run from repo root: Rscript validation/validate_missing_data.R  (~5-10 min, jackknife = n refits)

library(haven)
library(mmrm)
library(rbmi)

arm_lv <- c("Placebo", "Xanomeline Low Dose", "Xanomeline High Dose")
source("scripts/missing_data.R")
dir.create("validation/out", showWarnings = FALSE)

adqs <- as.data.frame(zap_labels(read_xpt("data/adqsadas.xpt")))
d <- adas_long(adqs, arm_lv)            # one row per pt x visit, CHG = NA if missing
d$USUBJID <- factor(d$USUBJID)
cat("pts:", nlevels(d$USUBJID), "| missing wk24:", sum(is.na(d$CHG[d$AVISIT == "Week 24"])), "\n")

res <- list()
add <- function(source, method, arm, est, se, lo, hi, p, df = NA) {
  res[[length(res) + 1]] <<- data.frame(source, method, arm, est, se, lo, hi, p, df)
}

# ---- 1. MMRM: hand-rolled gls vs mmrm ----
fit_gls <- fit_mmrm(d)
h <- mmrm_wk24(fit_gls, arm_lv)
for (i in seq_len(nrow(h))) with(h[i, ], add("hand-rolled (gls, resid df)", "MMRM", arm, est, se, lo, hi, p,
                                            fit_gls$dims$N - fit_gls$dims$p))

d_obs <- d[!is.na(d$CHG), ]
mmrm_form <- CHG ~ 0 + AVISIT + AVISIT:BASE + AVISIT:TRTP + SITEGR1 + us(AVISIT | USUBJID)
fits <- list(
  "mmrm (Satterthwaite)" = mmrm(mmrm_form, data = d_obs, reml = TRUE, method = "Satterthwaite"),
  "mmrm (Kenward-Roger)" = mmrm(mmrm_form, data = d_obs, reml = TRUE, method = "Kenward-Roger")
)
for (nm in names(fits)) {
  f <- fits[[nm]]
  for (a in arm_lv[-1]) {
    C <- setNames(numeric(length(coef(f))), names(coef(f)))
    C[paste0("AVISITWeek 24:TRTP", a)] <- 1
    t1 <- df_1d(f, C)
    q <- qt(.975, t1$df)
    add(nm, "MMRM", a, t1$est, t1$se, t1$est - q * t1$se, t1$est + q * t1$se, t1$p_val, t1$df)
  }
}

# covariance matrices should be the same model (REML, unstructured)
cat("\n-- covariance: hand-rolled gls --\n"); print(round(mmrm_sigma(fit_gls), 2))
cat("-- covariance: mmrm --\n"); print(round(unname(VarCorr(fits[[1]])), 2))

# ---- 2. MI: hand-rolled vs rbmi ----
# hand-rolled, exactly as the app runs it (prep_data.R): M = 100, seed 2024
for (m in c("MAR", "J2R", "CR", "CIR")) {
  p <- run_mi(d, fit_gls, arm_lv, m, M = 100, seed = 2024)
  for (i in seq_len(nrow(p))) with(p[i, ], add("hand-rolled (approx bayes)", paste("MI", m), arm, est, se, lo, hi, p))
}

# rbmi needs the intercurrent event per pt: first visit after the last observed one.
# visits after it get the strategy, intermittent gaps before it stay MAR (same as the app)
vis_n <- as.integer(d$AVISIT)
last_obs <- tapply(ifelse(is.na(d$CHG), 0L, vis_n), d$USUBJID, max)
dropouts <- names(last_obs)[last_obs < nlevels(d$AVISIT)]
ice <- function(strategy) data.frame(
  USUBJID = dropouts,
  AVISIT = levels(d$AVISIT)[last_obs[dropouts] + 1],
  strategy = strategy
)
cat("\ndropouts with an ICE:", length(dropouts), "\n")

vars <- set_vars(subjid = "USUBJID", visit = "AVISIT", outcome = "CHG", group = "TRTP",
                 covariates = c("BASE*AVISIT", "TRTP*AVISIT", "SITEGR1"), strategy = "strategy")
refs <- c("Placebo" = "Placebo", "Xanomeline Low Dose" = "Placebo", "Xanomeline High Dose" = "Placebo")

# wk24 ANCOVA on each imputed dataset, both active arms vs placebo in one model
# (rbmi::ancova does one comparison at a time, this keeps it identical to ancova24())
ancova_wk24 <- function(dat, ...) {
  dd <- dat[dat$AVISIT == "Week 24", ]
  f <- lm(CHG ~ TRTP + BASE + SITEGR1, data = dd)
  cf <- summary(f)$coefficients
  out <- lapply(arm_lv[-1], function(a) {
    nm <- paste0("TRTP", a)
    list(est = unname(cf[nm, 1]), se = unname(cf[nm, 2]), df = f$df.residual)
  })
  setNames(out, c("trt_low", "trt_high"))
}
par_arm <- c(trt_low = arm_lv[2], trt_high = arm_lv[3])

run_rbmi <- function(method, label, seed) {
  set.seed(seed)
  dr <- draws(data = d, data_ice = ice("MAR"), vars = vars, method = method, quiet = TRUE)
  for (s in c("MAR", "JR", "CR", "CIR")) {
    imp <- impute(dr, references = refs, update_strategy = ice(s))
    pl <- as.data.frame(pool(analyse(imp, fun = ancova_wk24)))
    for (i in seq_len(nrow(pl))) {
      add(label, paste("MI", sub("JR", "J2R", s)), par_arm[[pl$parameter[i]]],
          pl$est[i], pl$se[i], pl$lci[i], pl$uci[i], pl$pval[i])
    }
  }
}
run_rbmi(method_approxbayes(n_samples = 100), "rbmi (approx bayes)", seed = 2024)
run_rbmi(method_condmean(type = "jackknife"), "rbmi (cond mean + jackknife)", seed = 2024)

# ---- 3. compare against the criteria ----
res <- do.call(rbind, res)
res$arm <- factor(res$arm, arm_lv[-1])
write.csv(res, "validation/out/all_results.csv", row.names = FALSE)

pairs <- list(
  c(ref = "hand-rolled (gls, resid df)", test = "mmrm (Satterthwaite)", est_tol = 0.001, se_rel = 0.01),
  c(ref = "hand-rolled (approx bayes)",  test = "rbmi (approx bayes)",  est_tol = 0.2,   se_rel = 0.10)
)
chk <- do.call(rbind, lapply(pairs, function(pr) {
  a <- res[res$source == pr[["ref"]], ]; b <- res[res$source == pr[["test"]], ]
  m <- merge(a, b, by = c("method", "arm"), suffixes = c("_hand", "_pkg"))
  data.frame(
    method = m$method, arm = m$arm, vs = pr[["test"]],
    est_hand = m$est_hand, est_pkg = m$est_pkg, est_diff = m$est_pkg - m$est_hand,
    se_hand = m$se_hand, se_pkg = m$se_pkg, se_ratio = m$se_pkg / m$se_hand,
    p_hand = m$p_hand, p_pkg = m$p_pkg,
    pass = abs(m$est_pkg - m$est_hand) <= as.numeric(pr[["est_tol"]]) &
           abs(m$se_pkg / m$se_hand - 1) <= as.numeric(pr[["se_rel"]]) &
           (m$p_hand < .05) == (m$p_pkg < .05)
  )
}))
write.csv(chk, "validation/out/comparison.csv", row.names = FALSE)

cat("\n==== all results ====\n")
print(res[order(res$method, res$arm, res$source), ], digits = 3, row.names = FALSE)
cat("\n==== hand-rolled vs packages ====\n")
print(chk[, c("method", "arm", "vs", "est_diff", "se_ratio", "p_hand", "p_pkg", "pass")], digits = 3, row.names = FALSE)

# how much do Rubin's rules overstate the reference-based SEs? (jackknife / Rubin)
jk <- merge(res[res$source == "rbmi (cond mean + jackknife)", c("method", "arm", "se")],
            res[res$source == "rbmi (approx bayes)", c("method", "arm", "se")],
            by = c("method", "arm"), suffixes = c("_jack", "_rubin"))
jk$ratio <- jk$se_jack / jk$se_rubin
cat("\n==== SE: jackknife vs Rubin ====\n"); print(jk, digits = 3, row.names = FALSE)

cat("\nVALIDATION:", sum(chk$pass), "of", nrow(chk), "comparisons within the pre-set criteria\n")
for (p in c("mmrm", "rbmi")) cat(p, as.character(packageVersion(p)), "\n")
