# smoke test: run every server output once with default inputs and with a few filter changes.
# run from the repo root: Rscript tests/smoke.R
suppressPackageStartupMessages({ library(shiny); library(testthat) })
app <- shinyAppDir(".")
source("R/helpers.R")
adam <- readRDS("data/adam.rds")
ARMS_ALL <- levels(adam$adsl$TRT01A)

testServer(app, {
  session$setInputs(arms = ARMS_ALL, sex = c("F", "M"), agegr = c("<65", "65-80", ">80"), race = "All",
                    ae_trt = "Xanomeline High Dose", ae_top = 15, ae_sev = "All", ae_sev_mode = "worst",
                    ae_fdr = FALSE, km_ci = TRUE, md_arm = "Xanomeline High Dose")
  expect_equal(output$vb_n, "254")
  for (o in c("demog", "age_plot", "dispo", "butterfly", "volcano", "soc_heat", "km", "km_tab", "km_risk",
              "md_obs", "md_traj", "md_forest", "md_tip"))
    expect_true(nchar(paste(output[[o]], collapse = "")) > 0, info = o)
  expect_match(output$km_logrank, "Log-rank p")
  expect_match(output$km_tab, "4\\.15|5\\.03")

  # FDR toggle and worst-severity filter
  session$setInputs(ae_fdr = TRUE, ae_sev = "SEVERE")
  expect_true(all(ae_cmp()$qval >= ae_cmp()$pval))
  sev <- adae_f()
  expect_true(all(sev$AESEV == "SEVERE"))
  any_mode <- filter_severity(adam$adae, "MILD", "any")
  worst_mode <- filter_severity(adam$adae, "MILD", "worst")
  expect_lt(nrow(worst_mode), nrow(any_mode))

  # missing data page: 6 methods x 2 arms, and MAR mi shld land close to the mmrm
  est <- adam$adas$est
  expect_equal(nrow(est), 12)
  mm <- est$est[est$method == "MMRM (MAR)"]; mi <- est$est[est$method == "MI MAR"]
  expect_lt(max(abs(mm - mi)), 0.5)
  expect_match(output$md_tip_txt, "Xan High")

  # HR is matched by arm name when the low dose is filtered out
  session$setInputs(arms = c("Placebo", "Xanomeline High Dose"))
  expect_match(output$km_tab, "Xan High")
  expect_false(grepl("Xan Low", output$km_tab))
})
cat("smoke test passed\n")
