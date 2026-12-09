#!/usr/bin/env Rscript
# coloc.abf for IS proteome stage 2 inputs from scripts/is/prepare_is_proteome_coloc.py.
# usage: run_is_proteome_coloc.R <coloc_input_dir> <output_dir> <outcome=case_fraction> [...]
# The stroke outcome is case-control (type="cc", log-odds beta/varbeta). With beta and
# varbeta supplied, coloc uses the fixed cc prior SD 0.2, so the case fraction s only
# satisfies check_dataset; pass the published case/(case+control) for each outcome.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 3) stop("usage: run_is_proteome_coloc.R <input_dir> <output_dir> <outcome=s> [...]")
input_dir <- args[[1]]; output_dir <- args[[2]]
kv <- strsplit(args[-(1:2)], "=", fixed=TRUE)
case_fraction <- setNames(as.numeric(vapply(kv, `[`, "", 2)), vapply(kv, `[`, "", 1))
if (any(!is.finite(case_fraction) | case_fraction <= 0 | case_fraction >= 1)) stop("bad case fraction")
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
suppressPackageStartupMessages(library(coloc))

files <- sort(list.files(input_dir, pattern="\\.tsv\\.gz$", full.names=TRUE))
if (!length(files)) stop("no coloc input files")
rows <- list()
for (f in files) {
  id <- sub("\\.tsv\\.gz$", "", basename(f))
  dat <- read.delim(gzfile(f), stringsAsFactors=FALSE, check.names=FALSE)
  outcome <- unique(dat$outcome)
  if (length(outcome) != 1 || !(outcome %in% names(case_fraction))) stop(paste(id, "outcome case fraction missing"))
  dat <- dat[is.finite(dat$beta_pqtl) & is.finite(dat$se_pqtl) & dat$se_pqtl > 0 &
             is.finite(dat$beta_outcome_aligned) & is.finite(dat$se_outcome) & dat$se_outcome > 0 &
             is.finite(dat$maf_pqtl) & dat$maf_pqtl > 0 & dat$maf_pqtl <= 0.5, ]
  dat <- dat[!duplicated(dat$snp), ]
  if (nrow(dat) < 50) { message(id, ": too few SNPs (", nrow(dat), ")"); next }
  n1 <- as.integer(round(median(dat$n_pqtl, na.rm=TRUE)))
  d1 <- list(beta=dat$beta_pqtl, varbeta=dat$se_pqtl^2, snp=dat$snp, position=as.integer(dat$pos37),
             MAF=dat$maf_pqtl, N=n1, type="quant")
  d2 <- list(beta=dat$beta_outcome_aligned, varbeta=dat$se_outcome^2, snp=dat$snp,
             position=as.integer(dat$pos37), type="cc", s=case_fraction[[outcome]])
  check_dataset(d1); check_dataset(d2)
  for (p12 in c(1e-6, 5e-6, 1e-5)) {
    res <- coloc.abf(d1, d2, p1=1e-4, p2=1e-4, p12=p12)
    ss <- res$summary; rr <- res$results; top <- which.max(rr$SNP.PP.H4)
    rows[[length(rows)+1]] <- data.frame(
      locus=id, gene_symbol=dat$gene_symbol[1], assay=dat$assay[1], pqtl_ancestry=dat$pqtl_ancestry[1],
      outcome=outcome, p12=p12, nsnps=as.integer(ss[["nsnps"]]),
      PP.H0=ss[["PP.H0.abf"]], PP.H1=ss[["PP.H1.abf"]], PP.H2=ss[["PP.H2.abf"]],
      PP.H3=ss[["PP.H3.abf"]], PP.H4=ss[["PP.H4.abf"]],
      H4_over_H3H4=ss[["PP.H4.abf"]]/(ss[["PP.H3.abf"]]+ss[["PP.H4.abf"]]),
      top_snp=rr$snp[top], top_snp_PP.H4=rr$SNP.PP.H4[top], min_p_pqtl=min(dat$p_pqtl, na.rm=TRUE),
      min_p_outcome=min(dat$p_outcome, na.rm=TRUE), N_pqtl=n1, stringsAsFactors=FALSE)
    if (p12 == 5e-6) write.table(rr, file.path(output_dir, paste0(id, "_snps.tsv")), sep="\t", quote=FALSE, row.names=FALSE)
  }
}
if (!length(rows)) stop("no locus had enough SNPs")
summary <- do.call(rbind, rows)
summary <- summary[order(summary$p12, -summary$PP.H4), ]
write.table(summary, file.path(output_dir, "IS_PROTEOME_COLOC_SUMMARY.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("IS_PROTEOME_COLOC_PASS\n")
print(summary[summary$p12 == 5e-6, c("locus","nsnps","PP.H3","PP.H4","top_snp")])
