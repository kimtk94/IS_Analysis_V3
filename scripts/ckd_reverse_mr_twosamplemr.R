#!/usr/bin/env Rscript
# Re-run reverse MR (eGFRcrea -> plasma protein) with TwoSampleMR on the
# harmonized table written by `scripts/ckd_reverse_mr.py lookup`.
# These are the numbers to report; the Python IVW is a cross-check only.
# Usage: Rscript scripts/ckd_reverse_mr_twosamplemr.R <PROTEIN>_reverse_mr_harmonized.tsv <out_prefix>
suppressPackageStartupMessages(library(TwoSampleMR))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
d <- read.delim(args[1], stringsAsFactors = FALSE)
d$id.exposure <- d$exposure; d$id.outcome <- d$outcome
d$mr_keep <- TRUE
mr_res <- mr(d, method_list = c("mr_ivw", "mr_ivw_fe", "mr_weighted_median", "mr_egger_regression"))
het <- mr_heterogeneity(d)
ple <- mr_pleiotropy_test(d)
d$units.exposure <- "log_egfr"; d$units.outcome <- "SD"
steiger <- tryCatch(directionality_test(d), error = function(e) data.frame(error = conditionMessage(e)))
write.table(mr_res, paste0(args[2], "_mr.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(het, paste0(args[2], "_heterogeneity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(ple, paste0(args[2], "_egger_intercept.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(steiger, paste0(args[2], "_steiger.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(mr_res[, c("method", "nsnp", "b", "se", "pval")])
