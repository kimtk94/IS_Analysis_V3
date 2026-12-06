import subprocess,hashlib,zipfile,json,io,itertools
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pandas as pd,numpy as np
from scipy.stats import spearmanr,t
P=Path.cwd()
def sha(b):return hashlib.sha256(b).hexdigest()
pins={'SRR16961557':(15987496164,'c3abf011bc0a9f79c48e4e06c9dd99f6420f11ca51db021f50643895820a7e8d'),'SRR16961562':(15987252884,'74b87ec4ba36dc5277135866ac2033ad6a299cd2eb5f4f20b0405660a3b6a4b2'),'SRR16961564':(15990397473,'ed2472570bcfc51d75f4aca27952a7b58a58bfe466a851ba1447fd99b14589c4'),'SRR16961560':(15990080623,'0d52843750cf2ea7e2d195785ecdcef037716066f81535d35dd7d0571257254f'),'SRR16961563':(15989614206,'0720cd91dbe7a7ef839ab9dc7d2dc85c5f301dc4c1c570fd6e47a28f04304e41'),'SRR16961561':(15989501454,'b88706c83bc4c3ff138c69840fc925f25a704e7f0f90a5a764cd2d0d9b19e2cc'),'SRR16961559':(15988702712,'80adf7a096245f513fbfa1d2a8d0763639e26db03fd1841f1f16c305be290f57'),'SRR16961558':(15988193237,'7c036f59f2c6fb9ddd14b0b5a6c9491dc7cf365a01734c84f2d2a0981e0d4067')}
pre=json.loads((P/'glau_16h_source_preflight.json').read_text(encoding='utf8'))
assert pre['pair_count']==5 and pre['preflight_pass']==10
# Reuse local verified pilot ZIPs; only transfer missing successful artifacts.
def load(item):
    run,(aid,digest)=item
    f=P/f'glau_16h_verified_{run}.zip'
    if f.exists():b=f.read_bytes()
    else:b=subprocess.check_output(['gh','api',f'repos/kimtk94/IS_Analysis_V3/actions/artifacts/{aid}/zip'],timeout=100)
    assert sha(b)==digest,(run,'ZIP digest')
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        def rd(name):
            n=[n for n in z.namelist() if n.split('/')[-1]==name];assert len(n)==1
            return z.read(n[0])
        q=json.loads(rd('result.json')); assert q['run']==run and q['technical_status']=='TECHNICAL_PASS_SINGLE_RUN_TRANSCRIPT_QUANT'
        assert q['reference']['sha256']=='34f848e2dd9c2a4e30d6ff2c7918a3e06c51fe1716c1e955e71e0c36ce28d5ad' and q['index']['sha256']=='e69cabc41b41bba2a8c2b391ceba8bd4e8d11c62bf1c33cad4b7c66b97d0a952'
        assert .95<=q['paired_spot_fraction']<=1
        df=pd.read_csv(io.BytesIO(rd('abundance.tsv')),sep='\t')
        assert len(df)==207133 and df.target_id.is_unique and np.isfinite(df.iloc[:,1:]).all().all() and (df.iloc[:,1:]>=0).all().all() and abs(df.tpm.sum()-1e6)<=200
    if not f.exists():f.write_bytes(b)
    print('VERIFIED',run,aid,q['quantification']['p_pseudoaligned'],flush=True)
    return run,df.set_index('target_id'),{'artifact':aid,'sha256':digest,'paired_spot_fraction':q['paired_spot_fraction'],'pseudoaligned_pct':q['quantification']['p_pseudoaligned']}
with ThreadPoolExecutor(max_workers=2) as e: data=list(e.map(load,pins.items()))
frames={r:d for r,d,q in data};reports={r:q for r,d,q in data}
first=next(iter(frames.values()))
for r,d in frames.items():
    assert set(d.index)==set(first.index) and np.array_equal(d.reindex(first.index).length,first.length)
mpath=P/'discovery_mapping'/'tx2gene.tsv';assert sha(mpath.read_bytes())=='a19f7d801405f0ea734bb1f3bc2501102b609a8f3fc7c8ea33684d32e9db79ef'
mp=pd.read_csv(mpath,sep='\t',dtype=str).set_index('transcript_id');assert mp.index.is_unique
j=pd.DataFrame({r:d.tpm for r,d in frames.items()}).join(mp,how='left');assert j.gene_id.notna().all()
g=j.groupby('gene_id')[list(frames)].sum();assert len(g)==41130
pairs={k:v for k,v in pre['pairs'].items() if all(v[t]['run'] in frames for t in ('DEX','ETH'))};assert len(pairs)==3 and len(frames)==8
names=sorted(pairs);n=len(names)
qpath=P/'discovery_version_matched'/'reconstructed_ql.tsv';assert sha(qpath.read_bytes())=='aee2f6fff409c390bfc41911a589bd3e7944ecf3c9c32c8be97bef85154f486b'
q=pd.read_csv(qpath,sep='\t').set_index('gene_id').join(g,how='inner');assert len(q)==17420 and (q.DEX_FDR<.05).sum()==1438
ref=q.DEX_logFC.to_numpy();fixed=q.DEX_FDR.to_numpy()<.05
metrics={};detail=pd.DataFrame({'discovery_logFC':ref,'discovery_FDR':q.DEX_FDR},index=q.index)
for pc in [.1,1,5]:
    dy=np.array([np.log2((q[pairs[k]['DEX']['run']]+pc)/(q[pairs[k]['ETH']['run']]+pc)) for k in names]).T
    mu=dy.mean(1);med=np.median(dy,axis=1)
    # Descriptive exact sign-flip under exchangeability; not a donor-level inferential claim.
    flips=np.array(list(itertools.product([-1,1],repeat=n)))
    perm=np.abs(dy@flips.T/n);p=(perm>=np.abs(mu[:,None])-1e-12).mean(1)
    loo=np.stack([np.delete(dy,i,axis=1).mean(1) for i in range(n)],axis=1)
    for label,mask in [('all',np.ones(len(q),bool)),('fixed1438',fixed)]:
        x=ref[mask];y=mu[mask];z=med[mask];v=dy[mask];l=loo[mask]
        metrics[f'{label}|pc={pc}']={'n':len(x),'mean_direction':int((x*y>0).sum()),'median_direction':int((x*z>0).sum()),'mean_rho':float(spearmanr(x,y).statistic),'median_rho':float(spearmanr(x,z).statistic),'every_pair_direction':int(np.all(v*x[:,None]>0,axis=1).sum()),'every_loo_direction':int(np.all(l*x[:,None]>0,axis=1).sum()),'per_pair_direction':[int((x*v[:,i]>0).sum()) for i in range(n)],'loo_direction':[int((x*l[:,i]>0).sum()) for i in range(n)],'minimum_signflip_p':float(p[mask].min())}
    if pc==1:
        detail['mean_log2TPM_ratio']=mu;detail['median_log2TPM_ratio']=med;detail['descriptive_signflip_p']=p
        for i,k in enumerate(names):detail[k+'_log2TPM_ratio']=dy[:,i]
tag=f'glau_16h_{len(frames)}run_paired_snapshot_20261206'
dest=P/(tag+'.json'); tab=P/(tag+'.tsv.gz')
assert not dest.exists() and not tab.exists()
detail.to_csv(tab,sep='\t',compression={'method':'gzip','mtime':0})
out={'scope':'Interim fixed completed-run snapshot (8 libraries, 3 complete pairs and 2 unmatched libraries), not final 10-run DE. Isolate labels not independent donor certification. Gene TPM sum ratios are descriptive; no count-based DE, no threshold changes. Sign-flip assumes exchangeable independent pairs and is shown only as resolution diagnostic.','runs':reports,'pairs':names,'missing_runs':sorted(set(pre['pins'])-set(frames)),'matrix_shape':list(g.shape),'paired_matrix_shape':[len(g),2*n],'unmatched_runs':sorted(set(frames)-{v[t]['run'] for v in pairs.values() for t in ('DEX','ETH')}),'metrics':metrics,'detail_sha256':sha(tab.read_bytes())}
dest.write_text(json.dumps(out,indent=2),encoding='utf8')
print('RESULT',json.dumps(out),flush=True);print('OUTPUT_SHA256',sha(dest.read_bytes()),flush=True)


