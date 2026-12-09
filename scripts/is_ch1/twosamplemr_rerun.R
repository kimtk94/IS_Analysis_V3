#!/usr/bin/env Rscript
# Re-run IS ch1 MR with TwoSampleMR on the harmonized tables written by
# `scripts/is_ch1/mr_pipeline.py lookup` (one row per exposure x outcome x SNP).
# These are the numbers to report; the Python IVW screen is a cross-check.
# Usage: Rscript scripts/is_ch1/twosamplemr_rerun.R <out_dir> harm_*.tsv
suppressPackageStartupMessages(library(TwoSampleMR))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2)
out <- args[1]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
d <- do.call(rbind, lapply(args[-1], read.delim, stringsAsFactors = FALSE))
d <- d[is.finite(d$beta.exposure) & is.finite(d$beta.outcome) & d$se.outcome > 0, ]
d$id.exposure <- d$exposure; d$id.outcome <- d$outcome
d$mr_keep <- TRUE
methods <- c("mr_wald_ratio", "mr_ivw", "mr_ivw_fe", "mr_weighted_median", "mr_egger_regression")
mr_res <- mr(d, method_list = methods)
or <- generate_odds_ratios(mr_res)
het <- mr_heterogeneity(d, method_list = c("mr_ivw", "mr_egger_regression"))
ple <- mr_pleiotropy_test(d)
single <- mr_singlesnp(d)
w <- function(x, f) write.table(x, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE)
w(or, "twosamplemr_mr.tsv")
w(het, "twosamplemr_heterogeneity.tsv")
w(ple, "twosamplemr_egger_intercept.tsv")
w(single, "twosamplemr_singlesnp.tsv")
ivw <- or[or$method %in% c("Inverse variance weighted", "Wald ratio"), ]
print(ivw[, c("exposure", "outcome", "method", "nsnp", "or", "or_lci95", "or_uci95", "pval")], row.names = FALSE)
