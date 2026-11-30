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
                    ae_fdr = FALSE, km_ci = TRUE)
  expect_equal(output$vb_n, "254")
  for (o in c("demog", "age_plot", "dispo", "butterfly", "volcano", "soc_heat", "km", "km_tab", "km_risk"))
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

  # HR is matched by arm name when the low dose is filtered out
  session$setInputs(arms = c("Placebo", "Xanomeline High Dose"))
  expect_match(output$km_tab, "Xan High")
  expect_false(grepl("Xan Low", output$km_tab))
})
cat("smoke test passed\n")
