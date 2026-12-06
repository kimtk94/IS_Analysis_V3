import hashlib,json,csv,math
from pathlib import Path
import numpy as np,pandas as pd
P=Path.cwd()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def pin(p,h):assert sha(p)==h,(p,sha(p));return p
root=P/'glau_manuscript_integrated_20261206'
base=pin(root/'manuscript.md','a6314802a8ad1d3e739d1f9db0752def78b120c8e7c19ac7cd55bb4626bd1390').read_text(encoding='utf8')
d=pd.read_csv(pin(P/'glau_16h_official_5pair_verified_20261206.tsv.gz','60727e3aedf74ad5706f2b73f32c315585f2285f5a014d919dc7b8b6f3ccd9d9'),sep='\t',index_col=0);d.index=d.index.str.split('.').str[0];assert d.index.is_unique and len(d)==16052
r=pd.read_csv(pin(P/'discovery_version_matched/reconstructed_ql.tsv','aee2f6fff409c390bfc41911a589bd3e7944ecf3c9c32c8be97bef85154f486b'),sep='\t').set_index('gene_id');r.index=r.index.str.split('.').str[0];assert r.index.is_unique and len(r)==17420
core=(d.primary_FDR<.05)&(d.secondary_FDR<.05)&(d.primary_logFC*d.secondary_logFC>0)&d.all_LOO_FDR05_same_sign
same=core&d.fixed1438&(d.primary_logFC*d.discovery_logFC>0);opp=core&d.fixed1438&(d.primary_logFC*d.discovery_logFC<0);assert (core.sum(),same.sum(),opp.sum())==(612,155,4)
# Published source reports 6 pairs at 16h and 8 at 7d; recovered 5 and 8. Site and duration are identical indicators.
n=13; pair=np.repeat(np.arange(n),2);t=np.tile([0.,1.],n);late=(pair>=5).astype(float);site=late.copy();bank=late.copy()
D=np.eye(n)[pair];x=np.column_stack([D,t]);x1=np.column_stack([x,t*late]);x2=np.column_stack([x1,t*site]);x3=np.column_stack([x2,t*bank])
assert np.array_equal(t*late,t*site) and np.array_equal(t*site,t*bank)
design=[{'model':k,'rows':a.shape[0],'columns':a.shape[1],'rank':int(np.linalg.matrix_rank(a)),'residual_df':int(a.shape[0]-np.linalg.matrix_rank(a)),'nullity':int(a.shape[1]-np.linalg.matrix_rank(a))} for k,a in [('pair+treatment',x),('pair+treatment+treatment:duration',x1),('plus treatment:site',x2),('plus treatment:eye_bank',x3)]]
assert [v['rank'] for v in design]==[14,15,15,15]
# Threshold sensitivity only: original paper's wording differs between Results and Methods, do not claim exact replay.
z=d.join(r[['DEX_logFC','DEX_FDR']],how='inner');assert len(z)==15512 and ((z.DEX_FDR<.05)==z.fixed1438).all()
summary=[]
for cut in [0,1,2]:
 a=(r.DEX_FDR<.05)&(abs(r.DEX_logFC)>=cut);b=(d.primary_FDR<.05)&(abs(d.primary_logFC)>=cut);cc=(z.DEX_FDR<.05)&(z.primary_FDR<.05)&(abs(z.DEX_logFC)>=cut)&(abs(z.primary_logFC)>=cut)
 strict=same&(abs(d.primary_logFC)>=cut)&(abs(d.discovery_logFC)>=cut)
 strictopp=opp&(abs(d.primary_logFC)>=cut)&(abs(d.discovery_logFC)>=cut)
 summary.append({'minimum_absolute_log2FC':cut,'discovery_FDR05':int(a.sum()),'16h_primary_FDR05':int(b.sum()),'both_FDR05':int(cc.sum()),'both_FDR05_same_direction':int((cc&(z.DEX_logFC*z.primary_logFC>0)).sum()),'both_FDR05_opposite':int((cc&(z.DEX_logFC*z.primary_logFC<0)).sum()),'strict_same155_retained':int(strict.sum()),'strict_opposite4_retained':int(strictopp.sum())})
assert summary[0]['strict_same155_retained']==155
refs=[
 ('R1','2022','Short and long-term effect of dexamethasone on the transcriptome profile of primary human trabecular meshwork cells in vitro','10.1038/s41598-022-12443-7','35585182','https://pmc.ncbi.nlm.nih.gov/articles/PMC9117214/','Both PRJNA781014 and PRJNA729873; different eye banks, sites and sequencing providers; 100 nM DEX; reported n=6 and n=8.'),
 ('R2','2022','A Comparative Genome-Wide Transcriptome Analysis of Glucocorticoid Responder and Non-Responder Primary Human Trabecular Meshwork Cells','10.3390/genes13050882','35627267','https://pubmed.ncbi.nlm.nih.gov/35627267/','Same PRJNA729873; not an additional independent dataset.'),
 ('R3','2009','Glucocorticoids with different chemical structures but similar glucocorticoid receptor potency regulate subsets of common and unique genes in human trabecular meshwork cells','10.1186/1755-8794-2-58','19744340','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE16643','GSE16643, two strains; 1 uM, 24h, DMSO.'),
 ('R4','2019','Genomic/proteomic analyses of dexamethasone-treated human trabecular meshwork cells reveal a role for GULP1 and ABR in phagocytosis','','31516309','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124114','TM-2 and TM-4 from same donor; 6 days; two isolates not two independent donors.'),
 ('R5','2015','DNA Methylation Analysis of Human Trabecular Meshwork Cells During Dexamethasone Stimulation','10.1167/iovs.14-16008','26066748','https://pubmed.ncbi.nlm.nih.gov/26066748/','GSE65240; three batches, 100 nM, 14d; unique donors not certified.'),
 ('R6','2017','A Comparison of Gene Expression Profiles between Glucocorticoid Responder and Non-Responder Bovine Trabecular Meshwork Cells Using RNA Sequencing','10.1371/journal.pone.0169671','28068412','https://pmc.ncbi.nlm.nih.gov/articles/PMC5222504/','PRJNA315985; nominal stranded TruSeq library, empirical orientation unresolved.'),
 ('R7','','GSE301517 RNA-seq accession','','','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301517','Accession confirmed; full article linkage pending.'),
 ('R8','','GSE313736 sample GSM9373291','','','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9373291','Pooled before treatment; full study citation pending.'),
 ('R9','2016','Near-optimal probabilistic RNA-seq quantification','10.1038/nbt.3519','27043002','https://pubmed.ncbi.nlm.nih.gov/27043002/','Kallisto method.'),
 ('R10','2015','Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences','10.12688/f1000research.7563.1','','https://github.com/thelovelab/tximport','tximport method; DOI listed in official package repository.'),
 ('R11','2016','From reads to genes to pathways: differential expression analysis of RNA-Seq experiments using Rsubread and the edgeR quasi-likelihood pipeline','10.12688/f1000research.8987.2','27508061','https://pubmed.ncbi.nlm.nih.gov/27508061/','edgeR QL method.')]
tag='glau_provenance_and_threshold_20261207';out=P/tag;assert not out.exists();out.mkdir()
pd.DataFrame(refs,columns=['key','year','title','doi','pmid','source_url','scope']).to_csv(out/'references.tsv',sep='\t',index=False)
pd.DataFrame(design).to_csv(out/'design_identifiability.tsv',sep='\t',index=False)
pd.DataFrame(summary).to_csv(out/'effect_threshold_sensitivity.tsv',sep='\t',index=False)
# Explicitly supersede misleading "two studies" terminology without changing result counts.
changes=[
 ('across public trabecular meshwork (TM) expression studies','across public trabecular meshwork (TM) expression datasets'),
 ('with a 16-hour dataset (PRJNA781014; ten public libraries, five isolate pairs).','with a 16-hour dataset (PRJNA781014; ten public libraries, five isolate pairs). Both datasets were reported together in one published study [R1]; they represent distinct source centers and eye banks, not independent publications.'),
 ('Cross-source donor overlap, clinical phenotype and strandedness are unresolved; isolate pairing is not equivalent to authenticated independent donors.','The source article [R1] assigns the 16-hour arm to Liverpool, UK, and the 7-day arm to Aravind, India, with separate eye banks, extraction protocols and sequencing providers. This supports distinct source cohorts at publication level, but individual donor linkage is not fully authenticated. The published 7-day source is reused in [R2], not an additional replication. Treatment duration is perfectly confounded with center and eye bank; cross-cohort differences cannot identify a duration-specific effect. Clinical phenotype and strandedness remain unresolved.'),
 ('The convergence of two conditional human RNA-seq analyses','The convergence of two conditional human RNA-seq datasets from the same published report [R1]'),
 ('Differences in treatment duration, tissue/culture context, assay and estimator prevent attributing discordance specifically to time.','The original report assigns duration, center, eye bank, extraction and sequencing provider together [R1]. In the recovered 26-library paired design, adding both treatment-by-duration and treatment-by-center columns produces identical columns and rank deficiency; their separate effects cannot be identified. Differences cannot be attributed specifically to duration.'),
 ('Full formal bibliography and public release packaging remain pending.','A source-linked reference table (references.tsv) accompanies this draft. Full bibliography for GSE301517, GSE313736 and the exact IOVS supplementary input remains pending; public release packaging remains pending.')]
for a,b in changes:assert base.count(a)==1,a;base=base.replace(a,b)
base+='\n## Supplementary source-provenance and magnitude sensitivity\n\nThe original publication reports 199 and 525 DEGs for 16 h and 7 d, respectively, with an additional effect-size threshold [R1]. Its Results and Methods describe fold-change thresholds differently. The present FDR-only counts must not be compared as an exact replication. We therefore report fixed exploratory absolute log2FC thresholds of 0, 1 and 2 separately, retaining the original primary FDR threshold. See effect_threshold_sensitivity.tsv. These are sensitivity summaries of fitted coefficients, not new DE fits.\n\nThe source distinction is publication-supported, not individual-level independence certification. GSE124114 contains two isolates from one donor [R4]; GSE65240 contains three batches [R5], not three certified donors. See references.tsv for source links.\n'
(out/'manuscript_provenance_revised.md').write_text(base,encoding='utf8')
manifest={'scope':'Publication source audit and deterministic rank/magnitude sensitivity; not new DE, no individual donor certification. Source bibliography partial. Historical manuscript remains preserved.','parent':'deecaf9de697176b238f574dd9ac5cb549e01b73','source_refs':len(refs),'doi_present':sum(bool(x[3]) for x in refs),'design':design,'effect_sensitivity':summary,'outputs':{p.name:sha(p) for p in out.iterdir()}}
(out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf8')
print('RESULT',json.dumps(manifest),flush=True)

