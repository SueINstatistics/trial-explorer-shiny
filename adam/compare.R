# QC: compare my ADaM with the official PHUSE cdiscpilot01 ADaM, variable by variable
# a diff here is either my bug or a derivation rule I haven't matched yet; both get written up
# run after adam/adsl.R and adam/adqsadas.R

library(diffdf)
library(dplyr)
library(haven)

# xpt has no NA for character vars, so blanks in the PHUSE files = NA in mine.
# also drop labels/formats/haven metadata so only values are compared
strip <- function(x) { a <- attributes(x); attributes(x) <- a[names(a) %in% c("class", "levels")]; x }
clean <- function(d) {
  d <- as.data.frame(d)
  d[] <- lapply(d, function(x) strip(if (is.character(x)) dplyr::na_if(trimws(x), "") else x))
  d
}

# ---- ADSL ----
off_adsl <- read_xpt("data/adsl.xpt") |> clean() |> rename(TRTDURD = TRTDUR)
my_adsl  <- readRDS("adam/out/adsl.rds") |> clean()
vars <- intersect(names(my_adsl), names(off_adsl))

d1 <- diffdf(base = off_adsl[, vars], compare = my_adsl[, vars], keys = "USUBJID",
             suppress_warnings = TRUE)
print(d1)

# ---- ADQSADAS: analysis records only (what the efficacy tables use) ----
key <- c("USUBJID", "PARAMCD", "AVISITN")
off_adqs <- read_xpt("data/adqsadas.xpt") |> clean() |> filter(ANL01FL == "Y")
my_adqs  <- readRDS("adam/out/adqsadas.rds") |> clean() |> filter(ANL01FL == "Y")
vars2 <- c(key, "ADY", "AVAL", "BASE", "CHG", "ABLFL", "DTYPE")

d2 <- diffdf(base = off_adqs[, vars2], compare = my_adqs[, vars2], keys = key,
             suppress_warnings = TRUE)
print(d2)

# short summary for the README / LinkedIn
summ <- function(d, name) {
  if (!diffdf_has_issues(d)) return(cat(name, ": identical\n"))
  cat(name, ": differences found, see printout above\n")
}
summ(d1, "ADSL"); summ(d2, "ADQSADAS")
