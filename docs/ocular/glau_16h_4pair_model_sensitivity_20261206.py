import numpy as np, pandas as pd, json, hashlib
from pathlib import Path
from scipy.stats import t, spearmanr
# Reuse digest-pinned loader only, not prior comparative analysis.
P=Path.cwd()
src=(P/'glau_16h_8run_paired_snapshot_20261206.py').read_text(encoding='utf-8-sig')
exec(src.split('with ThreadPoolExecutor(max_workers=2) as e: data=list(e.map(load,pins.items()))')[0])
pins['SRR16961565']=(15991041146,'fb423745367e048a565139ce416c0b5ca0d2adeb428b59609d5bdfb688502877')
with ThreadPoolExecutor(max_workers=2) as e:data=list(e.map(load,pins.items()))
frames={r:d for r,d,q in data};reports={r:q for r,d,q in data}
assert len(frames)==9
pairs={k:v for k,v in pre['pairs'].items() if all(v[t]['run'] in frames for t in ('DEX','ETH'))}
names=sorted(pairs);assert len(names)==4
runs=[pairs[k][t]['run'] for k in names for t in ('ETH','DEX')]
mpath=P/'discovery_mapping'/'tx2gene.tsv';assert sha(mpath.read_bytes())=='a19f7d801405f0ea734bb1f3bc2501102b609a8f3fc7c8ea33684d32e9db79ef'
mp=pd.read_csv(mpath,sep='\t',dtype=str).set_index('transcript_id');assert mp.index.is_unique
first=frames[runs[0]];idx=first.index;assert set(idx)==set(mp.index)
m=mp.reindex(idx).gene_id
tp=[]; weighted=[];raw=[]
for r in runs:
    d=frames[r].reindex(idx);assert d.index.equals(idx) and np.array_equal(d.length,first.length) and np.isfinite(d.to_numpy()).all()
    tp.append(d.tpm.to_numpy()); weighted.append((d.tpm*d.eff_length).to_numpy());raw.append(float(d.est_counts.sum()))
def agg(a):return pd.DataFrame(np.array(a).T,index=idx,columns=runs).groupby(m).sum()
gt=agg(tp);gw=agg(weighted);assert len(gt)==41130
# Abundance-weighted effective length, mean across nonzero expression samples.
length=gw.div(gt.where(gt>0)); avg=length.mean(axis=1).fillna(1)
assert (avg>0).all()
scaled=gt.mul(avg,axis=0);scaled=scaled.div(scaled.sum(axis=0),axis=1).mul(raw,axis=1)
assert np.allclose(scaled.sum(axis=0),raw)
assert np.isfinite(scaled.to_numpy()).all()
# Prospective exploratory filter, identical across three models.
keep=(gt>=1).sum(axis=1)>=4
assert keep.sum()>0
# Median-ratio normalization uses genes positive in all eight libraries.
positive=(scaled>0).all(axis=1); z=np.log(scaled.loc[positive])
sf=np.exp(z.sub(z.mean(axis=1),axis=0).median(axis=0));sf/=np.exp(np.log(sf).mean())
norm=scaled.div(sf,axis=1); commonlib=float(np.median(norm.sum(axis=0)))
models={'logTPM_pc1':np.log2(gt+1),'lengthscaled_logCPM_pc1':np.log2(scaled.div(scaled.sum(axis=0),axis=1)*1e6+1),'lengthscaled_median_ratio_pc1':np.log2(norm/commonlib*1e6+1)}
qpath=P/'discovery_version_matched'/'reconstructed_ql.tsv';assert sha(qpath.read_bytes())=='aee2f6fff409c390bfc41911a589bd3e7944ecf3c9c32c8be97bef85154f486b'
q=pd.read_csv(qpath,sep='\t').set_index('gene_id');assert len(q)==17420 and (q.DEX_FDR<.05).sum()==1438
ref=q.DEX_logFC.reindex(gt.index);fixed=q.DEX_FDR.reindex(gt.index)<.05
def bh(p):
    a=np.asarray(p);o=np.argsort(a);v=np.minimum.accumulate((a[o]*len(a)/np.arange(1,len(a)+1))[::-1])[::-1];out=np.empty(len(a));out[o]=np.minimum(v,1);return out
def fit(item):
    name,y=item;d=y.to_numpy()[:,1::2]-y.to_numpy()[:,::2]
    mu=d.mean(1);se=d.std(1,ddof=1)/2
    valid=keep.to_numpy()&(se>0)
    p=np.ones(len(mu));p[valid]=2*t.sf(abs(mu[valid]/se[valid]),3)
    # Constant differences are not assigned infinite evidence; p=1.
    fdr=np.full(len(mu),np.nan);fdr[keep]=bh(p[keep])
    crit=t.ppf(.975,3);lo=mu-crit*se;hi=mu+crit*se;lo[se==0]=np.nan;hi[se==0]=np.nan
    ff=fixed.to_numpy();rr=ref.to_numpy();common=np.isfinite(rr)
    stats={'tested':int(keep.sum()),'nonzero_variance_tested':int(valid.sum()),'FDR_lt_0_05':int((fdr<.05).sum()),'fixed1438_tested':int((ff&keep).sum()),'fixed1438_FDR_lt_0_05':int((ff&(fdr<.05)).sum()),'fixed1438_direction':int((ff&(rr*mu>0)).sum()),'fixed1438_rho':float(spearmanr(rr[ff],mu[ff]).statistic),'all_common_rho':float(spearmanr(rr[common],mu[common]).statistic)}
    df=pd.DataFrame({name+'_effect':mu,name+'_CI_low':lo,name+'_CI_high':hi,name+'_p':np.where(keep,p,np.nan),name+'_FDR':fdr},index=gt.index)
    return name,stats,df
with ThreadPoolExecutor(max_workers=3) as e:fits=list(e.map(fit,models.items()))
detail=pd.concat([pd.DataFrame({'tested':keep,'discovery_logFC':ref,'fixed1438':fixed}),*[v[2] for v in fits]],axis=1)
all_sig=np.logical_and.reduce([v[2][v[0]+'_FDR'].to_numpy()<.05 for v in fits])
effects=np.array([v[2][v[0]+'_effect'] for v in fits]);same=(effects>0).all(0)|(effects<0).all(0)
tag='glau_16h_4pair_model_sensitivity_20261206'
files=[P/(tag+'.json'),P/(tag+'.tsv.gz'),P/(tag+'_lengthscaled.tsv.gz')]
assert not any(p.exists() for p in files)
detail.to_csv(files[1],sep='\t',compression={'method':'gzip','mtime':0})
scaled.to_csv(files[2],sep='\t',compression={'method':'gzip','mtime':0})
out={'scope':'Interim nine verified runs, four complete isolate pairs (eight libraries) only. Gene length-scaled estimated counts are not raw integers; Python reimplementation for sensitivity, not certified tximport output. Paired t tests on log-transformed abundance assume independent normally distributed isolate differences, which are unverified; conditional exploratory p/FDR/CI only. Fixed exploratory filter TPM >=1 in >=4 paired libraries, no selection of favorable models. Not edgeR QL, not final five-pair analysis.','runs':reports,'pairs':names,'paired_runs':runs,'excluded_unpaired_runs':sorted(set(frames)-set(runs)),'missing':sorted(set(pre['pins'])-set(frames)),'matrix_shape':list(scaled.shape),'median_ratio_positive_genes':int(positive.sum()),'median_ratio_factors':{k:float(v) for k,v in sf.items()},'models':{a:b for a,b,c in fits},'all_models_FDR_lt_0_05':int(all_sig.sum()),'all_models_FDR_and_same_sign':int((all_sig&same).sum()),'fixed1438_all_models_same_discovery_sign':int((fixed.to_numpy()&np.all(effects*ref.to_numpy()>0,axis=0)).sum()),'files':{p.name:sha(p.read_bytes()) for p in files[1:]}}
files[0].write_text(json.dumps(out,indent=2),encoding='utf8')
print('RESULT',json.dumps(out),flush=True);print('OUTPUT_SHA256',sha(files[0].read_bytes()),flush=True)

