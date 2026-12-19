# build every table, then run the independent QC
# Rscript tlf/run_all.R            (PHUSE ADaM)
# ADAM_SRC=mine Rscript tlf/run_all.R   (my ADaM from adam/)
for (p in c("t_14_1_01", "t_14_1_02", "t_14_3_01", "t_14_5_01")) {
  cat("----", p, "----\n")
  tryCatch(source(file.path("tlf", paste0(p, ".R")), local = new.env()),
           error = function(e) cat("FAILED:", conditionMessage(e), "\n"))
}
cat("---- QC ----\n")
source("tlf/qc/qc_tlf.R", local = new.env())
