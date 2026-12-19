# shared setup for the TLF programs
# input ADaM: the PHUSE versions in data/ by default. once adam/compare.R shows my ADaM
# matches, set ADAM_SRC=mine to build every table from my own derivations instead.
library(rtables)
library(tern)
library(dplyr)
library(haven)

arm_lv <- c("Placebo", "Xanomeline Low Dose", "Xanomeline High Dose")

read_adam <- function(name) {
  if (Sys.getenv("ADAM_SRC") == "mine" && file.exists(file.path("adam/out", paste0(name, ".rds")))) {
    d <- readRDS(file.path("adam/out", paste0(name, ".rds")))
  } else {
    d <- read_xpt(file.path("data", paste0(name, ".xpt")))
  }
  d |> zap_formats() |> as.data.frame()
}

adsl <- read_adam("adsl") |>
  mutate(TRT01P = factor(TRT01P, levels = arm_lv),
         TRT01A = factor(TRT01A, levels = arm_lv),
         AGEGR1 = factor(AGEGR1, levels = c("<65", "65-80", ">80")),
         SEX = factor(SEX, levels = c("F", "M")),
         RACE = factor(RACE))

# every output gets the same footer, like a CSR
src_footer <- function(prog, data) {
  c(paste0("Source: ", data, ". Program: tlf/", prog, ".R"),
    paste0("Run: ", format(Sys.time(), "%Y-%m-%d %H:%M %Z"), " | ADaM: ",
           if (Sys.getenv("ADAM_SRC") == "mine") "derived in adam/" else "PHUSE cdiscpilot01"))
}

save_tlf <- function(tbl, id) {
  dir.create("tlf/output", showWarnings = FALSE, recursive = TRUE)
  export_as_txt(tbl, file = file.path("tlf/output", paste0(id, ".txt")), paginate = FALSE)
  saveRDS(tbl, file.path("tlf/output", paste0(id, ".rds")))   # kept for QC
  cat("wrote", id, "\n")
}
