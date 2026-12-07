suppressPackageStartupMessages({library(Matrix);library(edgeR);library(jsonlite)})
args <- commandArgs(trailingOnly=TRUE)
task <- args[1]
res <- fromJSON("results/result.json",simplifyVector=FALSE)
emit <- function(status, extra=list()) {
  res$status <<- status
  res$scientific_status <<- "HOLD"
  for (n in names(extra)) res[[n]] <<- extra[[n]]
  write(toJSON(res,auto_unbox=TRUE,pretty=TRUE,na="null",digits=10),"results/result.json")
}
hold <- function(s) {emit("blocked",list(reason=s));quit(status=0)}
check <- function(ok,s) {if(!isTRUE(ok))hold(s)}
is_count <- function(x) all(is.finite(x)) && all(x>=0) && all(x==floor(x))
fit_counts <- function(x,design,group) {
  check(qr(design)$rank==ncol(design),"rank-deficient design")
  check(all(colSums(x)>0),"zero library size")
  y <- DGEList(x)
  keep <- filterByExpr(y,group=group)
  check(sum(keep)>100,"insufficient expressed genes")
  y <- calcNormFactors(y[keep,,keep.lib.sizes=FALSE],method="TMM")
  y <- estimateDisp(y,design,robust=TRUE)
  list(fit=glmQLFit(y,design,robust=TRUE),tested=sum(keep))
}
get_rows <- function(f,contrast,targets) {
  q <- glmQLFTest(f$fit,contrast=contrast)
  tab <- topTags(q,n=Inf,sort.by="none")$table
  allp <- vapply(targets,function(id) if(id %in% rownames(tab)) tab[id,"PValue"] else 1,numeric(1))
  rr <- lapply(names(targets),function(g) {
    id <- targets[[g]]
    if(is.na(id)||!id %in% rownames(tab)) return(list(gene=g,id=id,status="not_testable",p=NULL))
    z <- tab[id,]
    list(gene=g,id=id,status="tested",log2FC=unname(z$logFC),p=unname(z$PValue),genomewide_FDR=unname(z$FDR))
  })
  list(tested=f$tested,targets=rr,conservative_p=as.numeric(allp))
}
if(task=="muscle") {
  x <- as.matrix(read.table(gzfile(args[2]),header=TRUE,sep="\t",quote="\"",check.names=FALSE,row.names=1,comment.char=""))
  m <- read.delim(args[3],check.names=FALSE)
  check(nrow(x)==65217 && ncol(x)==81 && !anyDuplicated(rownames(x)) && !anyDuplicated(colnames(x)),"matrix dimensions/unique genes")
  check(is_count(x),"noninteger or invalid count input")
  check(setequal(colnames(x),m$sample),"sample identity mismatch")
  m <- m[match(colnames(x),m$sample),]
  m$donor <- factor(m$donor);m$condition <- factor(m$condition,levels=c("Baseline","1set","4set"))
  check(nlevels(m$donor)==27 && all(table(m$donor,m$condition)==1),"not 27 complete author triplets")
  design <- model.matrix(~donor+condition,data=m)
  f <- fit_counts(x,design,m$condition)
  targets <- c(SV2B="ENSG00000185518",ROBO2="ENSG00000185008")
  v1 <- rep(0,ncol(design));v4<-v1
  v1[match("condition1set",colnames(design))]<-1
  v4[match("condition4set",colnames(design))]<-1
  contrasts <- list(four_minus_one=v4-v1,one_minus_baseline=v1,four_minus_baseline=v4)
  out <- lapply(contrasts,function(v)get_rows(f,v,targets))
  adjusted <- p.adjust(unlist(lapply(out,function(z)z$conservative_p)),method="holm",n=6)
  k <- 0
  for(i in seq_along(out)) for(j in seq_along(out[[i]]$targets)) {k<-k+1;out[[i]]$targets[[j]]$holm_six<-adjusted[k]}
  emit("count_model_complete",list(samples=81,participants=27,genes=nrow(x),genes_tested=f$tested,design_rank=qr(design)$rank,contrasts=out,method="Paired donor-blocked TMM edgeR robust QL; four versus one set primary exploratory, baseline contrasts secondary. Holm six fixed gene-contrast tests; BH per genome-wide contrast. Not genotype-response replication."))
} else if(task=="oral") {
  x0 <- read.delim(gzfile(args[2]),check.names=FALSE,quote="",comment.char="",stringsAsFactors=FALSE)
  m <- read.delim(args[3],check.names=FALSE)
  check(all(c("gene_id","gene_name",m$sample)%in%names(x0))&&length(m$sample)==9,"count columns absent")
  check(!anyDuplicated(x0$gene_id),"duplicate gene IDs")
  x <- as.matrix(x0[,m$sample]);storage.mode(x)<-"double";rownames(x)<-x0$gene_id
  check(nrow(x)==60612 && ncol(x)==9 && is_count(x),"fixed count matrix failed")
  g <- factor(m$condition,levels=c("LNMminus","LNMplus"))
  check(all(table(g)==c(4,5)),"group sizes mismatch")
  targets <- sapply(c("SPP1","CXCR4"),function(s){r<-which(x0$gene_name==s);if(length(r)==1)x0$gene_id[r] else NA_character_})
  check(all(!is.na(targets)),"ambiguous or missing fixed symbol")
  f<-fit_counts(x,model.matrix(~g),g)
  z<-get_rows(f,c(0,1),targets)
  adj<-p.adjust(z$conservative_p,method="holm",n=2)
  for(i in seq_along(z$targets))z$targets[[i]]$holm_two<-adj[i]
  emit("count_model_complete",list(samples=9,group_sizes=list(LNMplus=5,LNMminus=4),genes=nrow(x),genes_tested=f$tested,results=z$targets,method="TMM edgeR robust QL, LNM+ vs LNM-, no covariate adjustment. Sensitivity of prior logCPM permutation, not independent replication. Small N and bulk composition limits."))
} else if(task=="ckd") {
  m <- read.table(gzfile(args[3]),header=TRUE,sep="\t",quote="\"",row.names=1,check.names=FALSE,comment.char="",stringsAsFactors=FALSE)
  check(nrow(m)==109741 && all(c("patient","condition.l1","subclass.l1","sex","library","experiment","tissue_type") %in% names(m)),"metadata dimensions/schema")
  x <- readRDS(gzfile(args[2],"rb"))
  check(inherits(x,"sparseMatrix") || is.matrix(x),"unreviewed RDS class")
  check(!is.null(rownames(x))&&!is.null(colnames(x))&&!anyDuplicated(rownames(x))&&!anyDuplicated(colnames(x)),"matrix identifier gate")
  check(ncol(x)==nrow(m)&&setequal(colnames(x),rownames(m)),"exact cell barcode match failed")
  m<-m[match(colnames(x),rownames(m)),,drop=FALSE]
  vals<-if(inherits(x,"sparseMatrix"))x@x else as.vector(x)
  check(all(is.finite(vals))&&all(vals>=0),"negative/nonfinite data")
  nfrac<-sum(vals!=floor(vals))
  emit("count_format_checked",list(matrix_genes=nrow(x),cells=ncol(x),nonzero_stored=length(vals),fractional_stored_values=nfrac))
  if(nfrac>0)hold("Public author matrix contains fractional corrected values. Locked integer-count NB plan not valid; no rounding or substitute test.")
  rm(vals);gc()
  sel<-m$subclass.l1=="PT" & m$condition.l1 %in% c("CKD","Ref")
  sel[is.na(sel)]<-FALSE;mm<-m[sel,,drop=FALSE]
  check(nrow(mm)>0 && !anyNA(mm$patient) && all(nzchar(mm$patient)),"PT donor identity")
  ds<-split(mm,mm$patient)
  check(all(vapply(ds,function(z)length(unique(z$condition.l1))==1&&length(unique(z$sex))==1,logical(1))),"inconsistent donor metadata")
  ncell<-table(mm$patient);pats<-names(ncell)
  g<-factor(mm$patient,levels=pats)
  agg<-as.matrix(x[,sel,drop=FALSE] %*% sparse.model.matrix(~g-1))
  colnames(agg)<-pats;rownames(agg)<-rownames(x)
  d<-data.frame(patient=pats,condition=vapply(pats,function(p)ds[[p]]$condition.l1[1],character(1)),sex=vapply(pats,function(p)ds[[p]]$sex[1],character(1)))
  aliases<-c(INHBB="ENSG00000163083",FAP="ENSG00000078098",AGER="ENSG00000204305")
  targets<-sapply(names(aliases),function(s){rr<-which(rownames(agg)==s|rownames(agg)==aliases[[s]]);if(length(rr)==1)rownames(agg)[rr] else NA_character_})
  check(!is.na(targets["INHBB"]),"primary gene not uniquely mapped")
  out<-list()
  for(th in c(20,50,100)){
    use<-as.integer(ncell[pats])>=th
    dd<-d[use,,drop=FALSE];dd$condition<-factor(dd$condition,levels=c("Ref","CKD"));dd$sex<-factor(dd$sex)
    tab<-table(dd$condition)
    if(any(tab<10)){out[[as.character(th)]]<-list(status="ineligible",donors=as.list(tab));next}
    overlap<-lapply(c("experiment","tissue_type"),function(n){u<-unique(mm[mm$patient %in% dd$patient,c("patient","condition.l1",n)]);t<-table(u$condition.l1,u[[n]]);list(levels=ncol(t),shared=sum(colSums(t>0)==2))})
    names(overlap)<-c("experiment","tissue_type")
    if(any(vapply(overlap,function(z)z$shared==0,logical(1)))){out[[as.character(th)]]<-list(status="blocked_perfect_technical_separation",donors=as.list(tab),overlap=overlap);next}
    modes<-list()
    for(adjust in c(TRUE,FALSE)){
      if(adjust&&(anyNA(dd$sex)||nlevels(dd$sex)<2)){modes[["sex_adjusted"]]<-list(status="not_estimable");next}
      design<-if(adjust)model.matrix(~condition+sex,data=dd) else model.matrix(~condition,data=dd)
      if(qr(design)$rank!=ncol(design)){modes[[if(adjust)"sex_adjusted" else "unadjusted"]]<-list(status="not_estimable");next}
      f<-fit_counts(agg[,use,drop=FALSE],design,dd$condition)
      v<-rep(0,ncol(design));v[match("conditionCKD",colnames(design))]<-1
      z<-get_rows(f,v,targets)
      adj<-p.adjust(z$conservative_p[2:3],method="holm",n=2)
      for(i in 2:3)z$targets[[i]]$holm_secondary<-adj[i-1]
      modes[[if(adjust)"sex_adjusted" else "unadjusted"]]<-z
    }
    out[[as.character(th)]]<-list(donors=as.list(tab),models=modes,technical_overlap=overlap)
  }
  tested<-sum(vapply(out,function(z)!is.null(z$models)&&any(vapply(z$models,function(v)!is.null(v$targets),logical(1))),logical(1)))
  emit(if(tested>0)"count_model_exploratory_complete" else "blocked",list(results=out,thresholds_modeled=tested,method="Donor-summed PT whole-universe TMM robust edgeR QL, CKD vs reference, >=10 donors/arm; 20/50/100 cells; with and without sex. Technical provenance, condition confounding, age and independent replication unresolved; scientific HOLD."))
} else hold("unknown count task")

