suppressPackageStartupMessages({library(Matrix);library(edgeR);library(jsonlite)})
a<-commandArgs(trailingOnly=TRUE);task<-a[1]
res<-fromJSON("results/result.json",simplifyVector=FALSE)
emit<-function(s,x=list()) {res$status<<-s;for(n in names(x))res[[n]]<<-x[[n]];write(toJSON(res,auto_unbox=TRUE,pretty=TRUE,na="null",digits=10),"results/result.json")}
hold<-function(s){emit("blocked",list(reason=s));quit(status=0)}
check<-function(ok,s){if(!isTRUE(ok))hold(s)}
if(task=="muscle_panel"){
  p<-fromJSON(a[4])
  check(nrow(p)==24&&!anyDuplicated(p$id),"fixed24 unique genes")
  x<-as.matrix(read.table(gzfile(a[2]),header=TRUE,sep="\t",quote="\"",check.names=FALSE,row.names=1,comment.char=""))
  m<-read.delim(a[3],check.names=FALSE)
  check(nrow(x)==65217&&ncol(x)==81&&!anyDuplicated(rownames(x))&&!anyDuplicated(colnames(x)),"matrix dimensions")
  check(all(is.finite(x))&&all(x>=0)&&all(x==floor(x)),"integer count gate")
  check(setequal(colnames(x),m$sample),"exact count sample match")
  m<-m[match(colnames(x),m$sample),];m$donor<-factor(m$donor);m$condition<-factor(m$condition,levels=c("Baseline","1set","4set"))
  check(nlevels(m$donor)==27&&all(table(m$donor,m$condition)==1),"27 complete triplets")
  design<-model.matrix(~donor+condition,m)
  check(qr(design)$rank==ncol(design)&&all(colSums(x)>0),"design/library gate")
  y<-DGEList(x);keep<-filterByExpr(y,group=m$condition)
  check(sum(keep)>100,"expression filter")
  y<-calcNormFactors(y[keep,,keep.lib.sizes=FALSE],method="TMM")
  y<-estimateDisp(y,design,robust=TRUE);fit<-glmQLFit(y,design,robust=TRUE)
  v1<-v4<-rep(0,ncol(design));v1[match("condition1set",colnames(design))]<-1;v4[match("condition4set",colnames(design))]<-1
  contrasts<-list(four_minus_one=v4-v1,one_minus_baseline=v1,four_minus_baseline=v4)
  out<-list();pv<-numeric(0)
  for(n in names(contrasts)){
    tab<-topTags(glmQLFTest(fit,contrast=contrasts[[n]]),n=Inf,sort.by="none")$table
    for(i in seq_len(nrow(p))){
      id<-p$id[i];testable<-id%in%rownames(tab)
      rr<-list(contrast=n,gene=p$symbol[i],id=id,status=if(testable)"tested" else if(id%in%rownames(x))"filtered" else "missing")
      if(testable){z<-tab[id,];rr$log2FC<-unname(z$logFC);rr$p<-unname(z$PValue);rr$genomewide_FDR<-unname(z$FDR)}
      pv<-c(pv,if(testable)rr$p else 1);out[[length(out)+1]]<-rr
    }
  }
  adj<-p.adjust(pv,method="holm",n=72)
  for(i in seq_along(out))out[[i]]$holm_72<-adj[i]
  emit("analysis_complete",list(participants=27,samples=81,genes=nrow(x),genes_tested=sum(keep),fixed_panel=24,results=out,limits="Exploratory fixed24 tissue perturbation analysis; three contrasts and 72-test Holm; not independent genotype-response or causal evidence."))
}else{
  m<-read.table(gzfile(a[3]),header=TRUE,sep="\t",quote="\"",row.names=1,check.names=FALSE,comment.char="",stringsAsFactors=FALSE)
  x<-readRDS(gzfile(a[2],"rb"))
  check(inherits(x,"sparseMatrix")&&nrow(x)==37080&&ncol(x)==109741&&nrow(m)==109741,"fixed sparse dimensions")
  check(!anyDuplicated(rownames(x))&&!anyDuplicated(colnames(x))&&setequal(colnames(x),rownames(m)),"exact cell barcode match")
  check(all(is.finite(x@x))&&all(x@x>=0)&&sum(x@x!=floor(x@x))==149561540,"fixed fractional format")
  m<-m[match(colnames(x),rownames(m)),,drop=FALSE]
  check(all(c("patient","condition.l1","subclass.l1","sex","experiment","tissue_type")%in%names(m)),"metadata schema")
  sel<-m$subclass.l1=="PT"&m$condition.l1%in%c("CKD","Ref");sel[is.na(sel)]<-FALSE
  mm<-m[sel,,drop=FALSE]
  check(nrow(mm)>0&&!anyNA(mm$patient)&&all(nzchar(mm$patient)),"PT donor identity")
  ds<-split(mm,mm$patient)
  check(all(vapply(ds,function(z)length(unique(z$condition.l1))==1&&length(unique(z$sex))==1,logical(1))),"donor conflict")
  cells<-table(mm$patient);pats<-names(cells);g<-factor(mm$patient,levels=pats)
  agg<-as.matrix(x[,sel,drop=FALSE]%*%sparse.model.matrix(~g-1))
  rownames(agg)<-rownames(x);colnames(agg)<-pats
  check(all(colSums(agg)>0),"zero donor library")
  d<-data.frame(patient=pats,condition=vapply(pats,function(p)ds[[p]]$condition.l1[1],character(1)),stringsAsFactors=FALSE)
  aliases<-c(INHBB="ENSG00000163083",FAP="ENSG00000078098",AGER="ENSG00000204305")
  targets<-lapply(names(aliases),function(s){k<-which(rownames(agg)==s|rownames(agg)==aliases[[s]]);if(length(k)==1)k else NA_integer_});names(targets)<-names(aliases)
  out<-list()
  for(th in c(20,50,100)){
    use<-as.integer(cells[pats])>=th;dd<-d[use,,drop=FALSE];ct<-table(factor(dd$condition,levels=c("Ref","CKD")))
    tech<-lapply(c("experiment","tissue_type"),function(n){u<-unique(mm[mm$patient%in%dd$patient,c("patient","condition.l1",n)]);t<-table(u$condition.l1,u[[n]]);list(levels=ncol(t),shared=sum(colSums(t>0)==2))});names(tech)<-c("experiment","tissue_type")
    if(any(ct<10)||any(vapply(tech,function(z)z$shared==0,logical(1)))){out[[as.character(th)]]<-list(status="blocked_design",donors=as.list(ct),technical_overlap=tech);next}
    cpm<-sweep(agg[,use,drop=FALSE],2,colSums(agg[,use,drop=FALSE]),"/")*1e6
    rr<-lapply(names(targets),function(s){
      i<-targets[[s]]
      if(is.na(i))return(list(gene=s,status="missing_or_ambiguous"))
      v<-log2(cpm[i,]+1)
      a<-v[dd$condition=="CKD"];b<-v[dd$condition=="Ref"]
      list(gene=s,status="descriptive_only",CKD_median=median(a),Ref_median=median(b),median_difference=median(a)-median(b),CKD_detected=sum(a>0),Ref_detected=sum(b>0))
    })
    out[[as.character(th)]]<-list(status="descriptive_only",donors=as.list(ct),technical_overlap=tech,targets=rr)
  }
  emit(if(any(vapply(out,function(z)z$status=="descriptive_only",logical(1))))"descriptive_analysis_complete" else "blocked",list(matrix_genes=37080,cells=109741,fractional_values=149561540,thresholds=out,limits="NEW exploratory descriptive corrected-value donor aggregates only, not locked primary raw-count model, no p-values, no rounding, no causal or clinical claims. Shared technical levels do not rule out confounding."))
}

