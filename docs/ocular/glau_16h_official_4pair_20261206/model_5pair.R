suppressPackageStartupMessages({library(tximport);library(edgeR);library(limma)})
d <- read.delim('quant/samples.tsv',stringsAsFactors=FALSE)
stopifnot(nrow(d)==10, length(unique(d$pair))==5, all(table(d$pair,d$condition)==1))
d$pair <- factor(d$pair); d$condition <- factor(d$condition,levels=c('ETH','DEX'))
design <- model.matrix(~pair+condition,d)
stopifnot(qr(design)$rank==6,nrow(design)-qr(design)$rank==4)
files <- setNames(file.path('quant',paste0(d$run,'.tsv')),d$run)
mp <- read.delim('quant/tx2gene.tsv',stringsAsFactors=FALSE)
stopifnot(nrow(mp)==207133,!anyDuplicated(mp[,1]))
ref <- read.delim('quant/discovery_ql.tsv',stringsAsFactors=FALSE)
stopifnot(nrow(ref)==17420,sum(ref$DEX_FDR<.05)==1438,!anyDuplicated(ref$gene_id))
types <- c('lengthScaledTPM','scaledTPM')
tx <- lapply(types,function(z) tximport(files,type='kallisto',tx2gene=mp,countsFromAbundance=z))
names(tx) <- types
stopifnot(all(vapply(tx,function(z) identical(dim(z$counts),c(41130L,10L)) && all(is.finite(z$counts)) && all(z$counts>=0),logical(1))))
y0 <- DGEList(tx[[1]]$counts)
keep <- filterByExpr(y0,group=d$condition)
stopifnot(sum(keep)>0)
write.table(data.frame(gene_id=rownames(y0),tested=keep), 'evidence/filter.tsv',sep='	',quote=FALSE,row.names=FALSE)
write.table(cbind(gene_id=rownames(y0),tx[[1]]$counts),'evidence/lengthScaledTPM.tsv',sep='	',quote=FALSE,row.names=FALSE)
summary <- list(); tables <- list()
for(n in types){
 y <- DGEList(tx[[n]]$counts[keep,,drop=FALSE])
 y <- calcNormFactors(y,method='TMM')
 y <- estimateDisp(y,design,robust=TRUE)
 fit <- glmQLFit(y,design,robust=TRUE)
 tt <- topTags(glmQLFTest(fit,coef='conditionDEX'),n=Inf,sort.by='none')$table
 stopifnot(nrow(tt)==sum(keep),all(is.finite(tt$logFC)),all(is.finite(tt$FDR)))
 tt$gene_id <- rownames(tt)
 j <- merge(ref,tt,by='gene_id')
 fx <- j$DEX_FDR<.05
 summary[[n]] <- data.frame(model=n,genes=nrow(tt),FDR05=sum(tt$FDR<.05),common=nrow(j),fixed1438_tested=sum(fx),fixed1438_direction=sum(j$DEX_logFC[fx]*j$logFC[fx]>0),fixed1438_FDR05=sum(j$FDR[fx]<.05),rho=cor(j$DEX_logFC[fx],j$logFC[fx],method='spearman'),common_dispersion=y$common.dispersion)
 tables[[n]] <- tt
 write.table(tt,file.path('evidence',paste0(n,'_QL.tsv')),sep='	',quote=FALSE,row.names=FALSE)
 write.table(y$samples,file.path('evidence',paste0(n,'_normalization.tsv')),sep='	',quote=FALSE,col.names=NA)
}
a <- merge(tables[[1]],tables[[2]],by='gene_id',suffixes=c('_length','_scaled'))
write.table(data.frame(shared_tested=nrow(a),shared_FDR05=sum(a$FDR_length<.05 & a$FDR_scaled<.05),shared_FDR05_same_sign=sum(a$FDR_length<.05 & a$FDR_scaled<.05 & a$logFC_length*a$logFC_scaled>0)), 'evidence/model_overlap.tsv',sep='	',quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,summary),'evidence/summary.tsv',sep='	',quote=FALSE,row.names=FALSE)
writeLines(capture.output(sessionInfo()),'evidence/sessionInfo.txt')
writeLines('Technical conditional 5 isolate pairs, unstranded Kallisto estimated counts; donor independence unresolved. No scientific promotion. Fixed primary filterByExpr grouped by treatment, no threshold selection. Package versions recorded; not exact historical discovery runtime.','evidence/scope.txt')
print(do.call(rbind,summary))

loo <- list()
primary <- tables[['lengthScaledTPM']]
for (p in levels(d$pair)) {
  ii <- d$pair!=p
  dd <- droplevels(d[ii,])
  x <- model.matrix(~pair+condition,dd)
  stopifnot(qr(x)$rank==5,nrow(x)-qr(x)$rank==3)
  y <- DGEList(tx[['lengthScaledTPM']]$counts[keep,ii,drop=FALSE])
  y <- calcNormFactors(y,method='TMM')
  y <- estimateDisp(y,x,robust=TRUE)
  fit <- glmQLFit(y,x,robust=TRUE)
  a <- topTags(glmQLFTest(fit,coef='conditionDEX'),n=Inf,sort.by='none')$table
  a$gene_id <- rownames(a)
  z <- merge(primary,a,by='gene_id',suffixes=c('_full','_loo'))
  stopifnot(nrow(z)==sum(keep))
  loo[[p]] <- data.frame(pair=p,n=nrow(z),FDR05=sum(z$FDR_loo<.05),rho=cor(z$logFC_full,z$logFC_loo,method='spearman'),full_FDR05_same_sign=sum(z$FDR_full<.05 & z$logFC_full*z$logFC_loo>0),full_FDR05_retained=sum(z$FDR_full<.05 & z$FDR_loo<.05 & z$logFC_full*z$logFC_loo>0))
  write.table(a,file.path('evidence',paste0('LOO_',p,'.tsv')),sep='	',quote=FALSE,row.names=FALSE)
}
write.table(do.call(rbind,loo),'evidence/LOO_summary.tsv',sep='	',quote=FALSE,row.names=FALSE)
