import subprocess,hashlib,zipfile,io,json
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr
P=Path.cwd()
def sha(b):return hashlib.sha256(b).hexdigest()
aid=15992206058;digest='50011750b8a8956f332597b975ac3e86b2745b7c878965761a7e8395f45b9e1b'
f=P/f'glau_16h_official_5pair_ql_{aid}.zip'
b=f.read_bytes() if f.exists() else subprocess.check_output(['gh','api',f'repos/kimtk94/IS_Analysis_V3/actions/artifacts/{aid}/zip'],timeout=100)
assert sha(b)==digest
z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None
def read(z,n):
    a=[x for x in z.namelist() if x.split('/')[-1]==n];assert len(a)==1,(n,z.namelist());return z.read(a[0])
def df(z,n):return pd.read_csv(io.BytesIO(read(z,n)),sep='\t')
old=P/'glau_16h_official_4pair_ql_15991043220.zip'
assert sha(old.read_bytes())=='4e444c2612f2439315a6b139d48956e797c527140b74cf0c8930fe68a445a526'
z4=zipfile.ZipFile(old)
pre=json.loads((P/'glau_16h_source_preflight.json').read_text())
pins=json.loads(read(z,'source_manifest.json'))
assert len(pins)==10 and len({v['run'] for v in pins})==10
for v in pins:
    assert sha((P/f"glau_16h_verified_{v['run']}.zip").read_bytes())==v['sha256']
for i,(k,v) in enumerate(sorted(pre['pairs'].items())):
    assert {(p['run'],p['condition']) for p in pins if p['pair']=='pair'+str(i+1)}=={(v[t]['run'],t) for t in ['ETH','DEX']}
mat=df(z,'lengthScaledTPM.tsv').set_index('gene_id');assert mat.shape==(41130,10) and mat.index.is_unique and np.isfinite(mat).all().all() and (mat>=0).all().all() and list(mat.columns)==[v['run'] for v in pins]
fil=df(z,'filter.tsv').set_index('gene_id');assert set(fil.index)==set(mat.index)
refp=P/'discovery_version_matched'/'reconstructed_ql.tsv';assert sha(refp.read_bytes())=='aee2f6fff409c390bfc41911a589bd3e7944ecf3c9c32c8be97bef85154f486b'
ref=pd.read_csv(refp,sep='\t').set_index('gene_id');fixed=set(ref.index[ref.DEX_FDR<.05]);assert len(fixed)==1438
def load(z,n):
    a=df(z,n).set_index('gene_id');assert a.index.is_unique and np.isfinite(a[['logFC','PValue','FDR']]).all().all() and a.FDR.between(0,1).all() and a.PValue.between(0,1).all();return a
tables={n:load(z,n+'_QL.tsv') for n in ['lengthScaledTPM','scaledTPM']}
a=tables['lengthScaledTPM'];bb=tables['scaledTPM'];assert set(a.index)==set(bb.index)==set(fil.index[fil.tested])
bb=bb.reindex(a.index)
loo=[load(z,f'LOO_pair{i}.tsv').reindex(a.index) for i in range(1,6)]
assert all(x.notna().all().all() for x in loo)
sig=a.FDR<.05;sigb=bb.FDR<.05;both=sig&sigb;signboth=a.logFC*bb.logFC>0
signall=np.all(np.column_stack([a.logFC*x.logFC>0 for x in loo]),axis=1)
sigall=np.all(np.column_stack([(x.FDR<.05)&(a.logFC*x.logFC>0) for x in loo]),axis=1)
fmask=a.index.isin(fixed);dr=ref.DEX_logFC.reindex(a.index)
same=a.logFC*dr>0;opp=a.logFC*dr<0
metrics={'tested':len(a),'primary_FDR05':int(sig.sum()),'secondary_FDR05':int(sigb.sum()),'both_FDR05':int(both.sum()),'both_FDR05_same_sign':int((both&signboth).sum()),'primary_FDR05_all_LOO_same_sign':int((sig&signall).sum()),'primary_FDR05_all_LOO_FDR05_same_sign':int((sig&sigall).sum()),'both_FDR05_all_LOO_FDR05_same_sign':int((both&signboth&sigall).sum()),'fixed1438_tested':int(fmask.sum()),'fixed1438_primary_same_direction':int((fmask&same).sum()),'fixed1438_primary_FDR05_same':int((fmask&sig&same).sum()),'fixed1438_primary_FDR05_opposite':int((fmask&sig&opp).sum()),'fixed1438_both_FDR05_same':int((fmask&both&signboth&same).sum()),'fixed1438_both_FDR05_all_LOO_same':int((fmask&both&signboth&sigall&same).sum()),'fixed1438_both_FDR05_all_LOO_opposite':int((fmask&both&signboth&sigall&opp).sum()),'fixed1438_rho':float(spearmanr(a.logFC[fmask],dr[fmask]).statistic)}
compare={}
for n,x in tables.items():
    y=load(z4,n+'_QL.tsv');j=x.join(y,lsuffix='_5',rsuffix='_4',how='inner')
    s4=j.FDR_4<.05;s5=j.FDR_5<.05
    compare[n]={'common':len(j),'rho':float(spearmanr(j.logFC_4,j.logFC_5).statistic),'four_FDR05_total':int((y.FDR<.05).sum()),'five_FDR05_total':int((x.FDR<.05).sum()),'four_FDR05_common':int(s4.sum()),'four_FDR05_retained_same_sign':int((s4&s5&(j.logFC_4*j.logFC_5>0)).sum()),'five_only_common':int((~s4&s5).sum())}
out={'scope':'Full public 10-library, five isolate-pair conditional exploratory QL. Donor independence and strandedness remain unresolved. LOO uses full fixed filter, not independent replication. No threshold or panel changes.','run':47658858999,'artifact':aid,'sha256':digest,'matrix_shape':list(mat.shape),'metrics':metrics,'compare4pair':compare,'summary':df(z,'summary.tsv').to_dict(orient='records'),'loo_summary':df(z,'LOO_summary.tsv').to_dict(orient='records'),'session':read(z,'sessionInfo.txt').decode(),'files':{n:sha(z.read(n)) for n in z.namelist() if not n.endswith('/')}}
tag='glau_16h_official_5pair_verified_20261206'
detail=pd.DataFrame({'primary_logFC':a.logFC,'primary_FDR':a.FDR,'secondary_logFC':bb.logFC,'secondary_FDR':bb.FDR,'discovery_logFC':dr,'fixed1438':fmask,'all_LOO_same_sign':signall,'all_LOO_FDR05_same_sign':sigall})
for i,x in enumerate(loo,1):detail[f'LOO{i}_logFC']=x.logFC;detail[f'LOO{i}_FDR']=x.FDR
p=P/(tag+'.tsv.gz');dest=P/(tag+'.json');assert not p.exists() and not dest.exists()
detail.to_csv(p,sep='\t',compression={'method':'gzip','mtime':0});out['detail_sha256']=sha(p.read_bytes())
dest.write_text(json.dumps(out,indent=2),encoding='utf8')
if not f.exists():f.write_bytes(b)
print('RESULT',json.dumps({k:out[k] for k in ['matrix_shape','metrics','compare4pair','summary','loo_summary','detail_sha256']}),flush=True);print('OUTPUT_SHA256',sha(dest.read_bytes()),flush=True)

