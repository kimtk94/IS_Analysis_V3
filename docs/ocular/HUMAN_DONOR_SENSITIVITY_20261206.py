import os,pathlib,csv,json,hashlib,math
import numpy as np
from scipy.stats import spearmanr,t
from concurrent.futures import ThreadPoolExecutor
d=pathlib.Path(os.environ['TEMP'])/'master-glau-filter-provenance-20261206'
out=d.parent/'master-glau-donor-sensitivity-20261206'; out.mkdir(exist_ok=True)
m=d.parent/'master-glau-47256253756'/'glau-gene-matrix-design'/'gene_lengthscaled_counts.tsv'
meta=m.parent/'ena_public_sample_metadata.tsv'
ql=d/'original'/'paired_ql.tsv'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(m)=='c46253d60b6160afe6823e15632dab457fda2e95e6a7973bd084192736001906'
assert sha(ql)=='d16565784af12d95a6dae97b4157f717dcd73122e71be4a9cdbca03dbf417c98'
assert sha(meta)=='6d5ae6bdb5bfc053ad226fc2877214d519f002fade6124e1cb107a02b0351496'
with m.open() as f:
 r=csv.reader(f,delimiter='\t'); hdr=next(r); rows=list(r)
genes=[r[0] for r in rows]; x=np.array([r[1:] for r in rows],dtype=float)
assert x.shape==(41130,16) and len(set(genes))==41130
gi={g:i for i,g in enumerate(genes)}
with ql.open() as f: q=list(csv.DictReader(f,delimiter='\t'))
idx=np.array([gi[r['gene_id']] for r in q]); ref=np.array([float(r['DEX_logFC']) for r in q]); refint=np.array([float(r['interaction_logFC']) for r in q])
fixed=np.array([float(r['DEX_FDR'])<.05 for r in q]); large=fixed & (abs(ref)>=1)
assert len(q)==17420 and fixed.sum()==1438 and large.sum()==572
with meta.open() as f: mm=list(csv.DictReader(f,delimiter='\t'))
pairs={}
for r in mm:
 a=r['sample_alias']; group={'NextSeq 500 sequencing: GC-Responder':'R','NextSeq 500 sequencing: GC-nonResponder':'NR'}[r['experiment_title']]
 p=pairs.setdefault(a[:-3],{'group':group}); assert p['group']==group and a[-3:] not in p
 p[a[-3:]]=hdr.index(r['run_accession'])-1
p=[v for _,v in sorted(pairs.items())]; assert len(p)==8 and all(set(v)=={'group','DEX','ETH'} for v in p)
R=np.array([v['group']=='R' for v in p]); assert R.sum()==4
cpm=x[idx,:]/x.sum(axis=0)*1e6
def run(pc):
 z=np.log2(cpm+pc)
 delta=np.column_stack([z[:,v['DEX']]-z[:,v['ETH']] for v in p])
 ar=delta[:,R]; an=delta[:,~R]; avg=(ar.mean(1)+an.mean(1))/2; inter=ar.mean(1)-an.mean(1)
 loo=[]; iloo=[]
 for j in range(8):
  keep=np.arange(8)!=j; a=delta[:,keep&R].mean(1); b=delta[:,keep&~R].mean(1)
  loo.append((a+b)/2); iloo.append(a-b)
 loo=np.column_stack(loo); iloo=np.column_stack(iloo)
 # Descriptive per-gene Welch intervals for equal-weight group means; selection invalidates confirmatory coverage.
 vr=ar.var(1,ddof=1)/4; vn=an.var(1,ddof=1)/4; den=vr**2/3+vn**2/3
 df=np.divide((vr+vn)**2,den,out=np.full(len(q),6.),where=den>0)
 half=t.ppf(.975,df)*np.sqrt(vr+vn)/2
 same=(np.sign(avg)==np.sign(ref)); stable=(np.sign(loo)==np.sign(ref[:,None])).all(1)
 both=(np.sign(ar.mean(1))==np.sign(ref))&(np.sign(an.mean(1))==np.sign(ref))
 indiv=(np.sign(delta)==np.sign(ref[:,None])).all(1)
 istable=(np.sign(iloo)==np.sign(inter[:,None])).all(1)&(inter!=0)
 groups={}
 for name,mask in [('all_tested',np.ones(len(q),bool)),('fixed1438',fixed),('fixed572',large)]:
  groups[name]={'n':int(mask.sum()),'direction_matches_ql':int((same&mask).sum()),'all8_lodo_match_ql':int((stable&mask).sum()),'both_group_means_match_ql':int((both&mask).sum()),'all8_donors_match_ql':int((indiv&mask).sum()),'descriptive_CI_excludes_zero_in_QL_direction':int((mask&((avg-half>0)&(ref>0)|(avg+half<0)&(ref<0))).sum()),'median_abs_logcpm_effect':float(np.median(abs(avg[mask]))),'spearman_ql':float(spearmanr(avg[mask],ref[mask]).statistic),'interaction_lodo_sign_stable':int((istable&mask).sum()),'interaction_spearman_ql':float(spearmanr(inter[mask],refint[mask]).statistic)}
 return pc,groups,stable,both,avg,half
with ThreadPoolExecutor(max_workers=3) as pool: results=list(pool.map(run,[.1,1.,10.]))
joint=np.logical_and.reduce([r[2] for r in results]); bothjoint=np.logical_and.reduce([r[3] for r in results])
report={'scope':'within-discovery-cohort descriptive sensitivity, not independent replication or QL refit; library-size CPM, equal responder-stratum weighting in every leave-one-donor-out contrast; no new gene selection or significance claims','sources':{'matrix_sha256':sha(m),'ql_sha256':sha(ql),'metadata_sha256':sha(meta),'artifacts':[15804921082,15819865143]},'prespecified_for_this_analysis':{'pseudocounts':[.1,1,10],'fixed_sets':[17420,1438,572],'folds':8,'group_sizes':[4,4]},'by_pseudocount':{str(r[0]):r[1] for r in results},'all_pseudocounts_and_all8_lodo_match_ql':{str(int(mask.sum())):int((joint&mask).sum()) for mask in [np.ones(len(q),bool),fixed,large]},'both_group_means_match_ql_all_pseudocounts':{str(int(mask.sum())):int((bothjoint&mask).sum()) for mask in [np.ones(len(q),bool),fixed,large]},'scientific_status':'HOLD','limitations':['Same cohort used for DEG discovery. CI is descriptive, unadjusted for multiplicity/selection. Not edgeR refit, TMM sensitivity, or proof of responder interaction.','length-scaled estimated counts, not raw integer counts; no donor-level expression exported.','S1b donor-code discrepancy retained.']}
f=out/'donor_sensitivity.json'; f.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8'); print(json.dumps(report,indent=2));print('report_sha256',sha(f))

