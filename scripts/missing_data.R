# missing data sensitivity for ADAS-Cog (ACTOT) change from baseline at wk 24
# the pilot study used LOCF and ~40% of the xanomeline pts dropped out (mostly skin AEs),
# so the q here is: does the answer change if we handle dropout differently?
#
# mmrm / rbmi arent always installable (and dont run in webR), so this is a small
# hand-rolled version: MMRM via nlme::gls (unstructured cov), then an approx bayesian
# reference-based MI in the spirit of Carpenter, Roger & Kenward (2013).
# lives in scripts/ (not R/) so shiny + shinylive dont load it. prep_data.R runs it once
# and the app only reads the saved results.

ADAS_VIS <- c("Week 8", "Week 16", "Week 24")

# wide-ish long data: one row per subject x visit, CHG = NA when not observed
adas_long <- function(adqs, arm_lv) {
  obs <- adqs[adqs$PARAMCD == "ACTOT" & adqs$EFFFL == "Y" & adqs$DTYPE == "", ]
  base <- obs[obs$AVISITN == 0, c("USUBJID", "TRTP", "SITEGR1", "BASE")]
  grid <- merge(base, data.frame(AVISIT = ADAS_VIS), by = NULL)
  # a couple pts have 2 wk8 records, ANL01FL marks the one to use
  post <- obs[obs$AVISIT %in% ADAS_VIS & obs$ANL01FL == "Y", c("USUBJID", "AVISIT", "CHG")]
  d <- merge(grid, post, all.x = TRUE)
  d$TRTP <- factor(d$TRTP, levels = arm_lv)
  d$AVISIT <- factor(d$AVISIT, levels = ADAS_VIS)
  d$SITEGR1 <- factor(d$SITEGR1)
  d[order(d$USUBJID, d$AVISIT), ]
}

# LOCF wk24 straight from the ADaM (what the CSR did), for comparison
adas_locf24 <- function(adqs, arm_lv) {
  d <- adqs[adqs$PARAMCD == "ACTOT" & adqs$EFFFL == "Y" & adqs$AVISITN == 24 &
              adqs$ANL01FL == "Y", c("USUBJID", "TRTP", "SITEGR1", "BASE", "CHG", "DTYPE")]
  d$TRTP <- factor(d$TRTP, levels = arm_lv)
  d$SITEGR1 <- factor(d$SITEGR1)
  d
}

MMRM_FORM <- CHG ~ 0 + AVISIT + AVISIT:BASE + AVISIT:TRTP + SITEGR1

fit_mmrm <- function(d) {
  d <- d[!is.na(d$CHG), ]
  d$vis_i <- as.integer(d$AVISIT)
  nlme::gls(MMRM_FORM, data = d, method = "REML", na.action = na.omit,
            correlation = nlme::corSymm(form = ~ vis_i | USUBJID),
            weights = nlme::varIdent(form = ~ 1 | AVISIT))
}

# 3x3 cov matrix out of the gls fit (visit order = ADAS_VIS)
# built from the corSymm coefs directly. corMatrix()[[1]] only works if the
# first subject happens to have all 3 visits, which is luck not a guarantee
mmrm_sigma <- function(fit) {
  k <- length(ADAS_VIS)
  R <- diag(k)
  R[lower.tri(R)] <- coef(fit$modelStruct$corStruct, unconstrained = FALSE)
  R[upper.tri(R)] <- t(R)[upper.tri(R)]
  w <- coef(fit$modelStruct$varStruct, unconstrained = FALSE, allCoef = TRUE)
  s <- fit$sigma * w[ADAS_VIS]
  diag(s) %*% R %*% diag(s)
}

# wk24 trt diffs (active - pbo) from the mmrm, w/ 95% CI
mmrm_wk24 <- function(fit, arm_lv) {
  b <- coef(fit); V <- vcov(fit)
  out <- lapply(arm_lv[-1], function(a) {
    nm <- paste0("AVISITWeek 24:TRTP", a)
    est <- unname(b[nm]); se <- sqrt(V[nm, nm])
    df <- fit$dims$N - fit$dims$p   # residual df, a bit generous vs kenward-roger
    data.frame(arm = a, est = est, se = se,
               lo = est - qt(.975, df) * se, hi = est + qt(.975, df) * se,
               p = 2 * pt(-abs(est / se), df))
  })
  do.call(rbind, out)
}

# ancova on wk24 (used for LOCF and for each imputed dataset)
ancova24 <- function(d24, arm_lv) {
  f <- lm(CHG ~ TRTP + BASE + SITEGR1, data = d24)
  cf <- summary(f)$coefficients
  data.frame(arm = arm_lv[-1], est = cf[paste0("TRTP", arm_lv[-1]), 1],
             se = cf[paste0("TRTP", arm_lv[-1]), 2], df = f$df.residual)
}

# rubin's rules w/ barnard-rubin df
pool_rubin <- function(ests) {
  do.call(rbind, lapply(split(ests, factor(ests$arm, unique(ests$arm))), function(x) {  # keep arm order
    m <- nrow(x); qbar <- mean(x$est)
    ubar <- mean(x$se^2); b <- var(x$est)
    tv <- ubar + (1 + 1/m) * b
    lam <- (1 + 1/m) * b / tv
    nu_old <- (m - 1) / lam^2
    nu_obs <- (x$df[1] + 1) / (x$df[1] + 3) * x$df[1] * (1 - lam)
    nu <- 1 / (1/nu_old + 1/nu_obs)
    se <- sqrt(tv)
    data.frame(arm = x$arm[1], est = qbar, se = se,
               lo = qbar - qt(.975, nu) * se, hi = qbar + qt(.975, nu) * se,
               p = 2 * pt(-abs(qbar / se), nu))
  }))
}

# one imputation draw. method = MAR / J2R / CR / CIR
# imp24 flags rows where wk24 was imputed (needed for the delta shift later)
impute_once <- function(d, fit, arm_lv, method = "MAR", beta = NULL, Sig = NULL) {
  if (is.null(beta)) beta <- coef(fit)
  if (is.null(Sig)) Sig <- mmrm_sigma(fit)
  ref <- arm_lv[1]
  X_for <- function(dd, arm) {
    dd$TRTP <- factor(arm, levels = arm_lv)
    mm <- model.matrix(update(MMRM_FORM, NULL ~ .), dd)
    mm[, names(beta), drop = FALSE] %*% beta
  }
  d$imp24 <- d$AVISIT == "Week 24" & is.na(d$CHG)
  out <- split(d, d$USUBJID)
  out <- lapply(out, function(s) {
    miss <- is.na(s$CHG)
    if (!any(miss)) return(s)
    own <- as.character(s$TRTP[1])
    mu_own <- X_for(s, own)
    mu_ref <- X_for(s, ref)
    obs_i <- which(!miss)
    last <- if (length(obs_i)) max(obs_i) else 0
    after <- seq_along(miss) > last   # visits after dropout
    mu <- mu_own
    if (own != ref && method != "MAR") {
      if (method == "CR") mu <- mu_ref
      if (method == "J2R") mu[after] <- mu_ref[after]
      if (method == "CIR") {
        # keep the trt diff they had at last visit, then track ref
        gap <- if (last > 0) mu_own[last] - mu_ref[last] else 0
        mu[after] <- mu_ref[after] + gap
      }
    }
    # intermittent missing (before last obs) stays MAR under own arm
    m <- which(miss)
    if (length(obs_i)) {
      S_mo <- Sig[m, obs_i, drop = FALSE]
      S_oo_inv <- solve(Sig[obs_i, obs_i, drop = FALSE])
      cm <- mu[m] + S_mo %*% S_oo_inv %*% (s$CHG[obs_i] - mu[obs_i])
      cv <- Sig[m, m, drop = FALSE] - S_mo %*% S_oo_inv %*% t(S_mo)
    } else {
      cm <- mu[m]; cv <- Sig[m, m, drop = FALSE]
    }
    s$CHG[m] <- as.vector(cm + t(chol(cv + diag(1e-8, length(m)))) %*% rnorm(length(m)))
    s
  })
  do.call(rbind, out)
}

# draw params from approx posterior: beta ~ N(bhat, V), Sigma ~ inv-wishart around Sighat
# not a full gibbs sampler like rbmi but close enough for a sensitivity check
# (chol not MASS::mvrnorm, mvrnorm uses eigen() so draws change across BLAS builds)
draw_params <- function(fit, n_subj) {
  b <- coef(fit) + drop(rnorm(length(coef(fit))) %*% chol(vcov(fit)))
  S <- mmrm_sigma(fit)
  W <- stats::rWishart(1, n_subj, solve(S) / n_subj)[, , 1]
  list(beta = b, Sig = solve(W))
}

# returns the M imputed wk24 datasets
impute_m <- function(d, fit, arm_lv, method = "MAR", M = 50, seed = 1) {
  set.seed(seed)
  n <- length(unique(d$USUBJID))
  lapply(seq_len(M), function(i) {
    pr <- draw_params(fit, n)
    di <- impute_once(d, fit, arm_lv, method, pr$beta, pr$Sig)
    di[di$AVISIT == "Week 24", ]
  })
}

pool_imps <- function(imps, arm_lv) pool_rubin(do.call(rbind, lapply(imps, ancova24, arm_lv = arm_lv)))

run_mi <- function(d, fit, arm_lv, method = "MAR", M = 50, seed = 1) {
  pool_imps(impute_m(d, fit, arm_lv, method, M, seed), arm_lv)
}

# tipping pt grid: shift imputed wk24 values in the active arms by dA and in pbo by dP
# (higher ADAS-Cog = worse, so dA > 0 means dropouts on drug did worse than MAR says)
# the shift doesnt change the MAR draws so we reuse one set of imputations
tipping_grid <- function(imps, arm_lv, dA = seq(-8, 4, 1), dP = seq(-4, 4, 2)) {
  g <- expand.grid(dA = dA, dP = dP)
  res <- lapply(seq_len(nrow(g)), function(i) {
    sh <- lapply(imps, function(x) {
      is_p <- x$TRTP == arm_lv[1]
      x$CHG <- x$CHG + x$imp24 * ifelse(is_p, g$dP[i], g$dA[i])
      x
    })
    cbind(g[i, ], pool_imps(sh, arm_lv), row.names = NULL)
  })
  do.call(rbind, res)
}

# plain-english line for the tipping pt panel
tipping_text <- function(tg, arm, mar_row) {
  x <- tg[tg$arm == arm & tg$dP == 0, ]
  x <- x[order(x$dA), ]
  sig_mar <- mar_row$p < 0.05
  base <- sprintf("Under MAR the %s vs placebo difference at week 24 is %.2f points (p = %.3f).",
                  short_arm[[arm]], mar_row$est, mar_row$p)
  sig <- x$p < 0.05
  if (!sig_mar) {
    if (!any(sig)) {
      return(paste(base, sprintf(
        "It stays non-significant across every shift tried (%+g to %+g points on the dropouts), so the null result isnt an artefact of how missing data was handled.",
        min(x$dA), max(x$dA))))
    }
    tip <- max(x$dA[sig])
    return(paste(base, sprintf(
      "It only turns significant if dropouts on drug did about %.0f points better than MAR predicts, which is a big ask given they mostly left for AEs.",
      abs(tip))))
  }
  if (all(sig)) return(paste(base, "It stays significant across the whole grid, so the result is robust to these MNAR shifts."))
  tip <- min(x$dA[!sig])
  paste(base, sprintf("Significance is lost once dropouts on drug are assumed %.0f points worse than MAR predicts.", tip))
}
