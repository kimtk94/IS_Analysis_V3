import subprocess,hashlib,zipfile,io,json,gzip,collections
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
P=Path.cwd()
def sha(b):return hashlib.sha256(b).hexdigest()
def zip_pin(name,h):
 b=(P/name).read_bytes();assert sha(b)==h,(name,sha(b));z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None;return z
def tab(z,n):return pd.read_csv(io.BytesIO(gzip.decompress(z.read(n)) if n.endswith('.gz') else z.read(n)),sep='\t',dtype=str)
def ids(series):
 a=series.str.split('.').str[0];assert not a.isna().any();return a
raw=zip_pin('glau_source_15909255028.zip','5f1fe8182cd5b7db55c1bb2731078ce75a51e3cd1282c4c8229e34335db74f84')
assert json.loads(raw.read('rest/release_start.json'))==json.loads(raw.read('rest/release_end.json'))=={'releases':[116]}
p=zip_pin('glau_source_14912728421.zip','5ad39d6fb293130492e66c713ff7d155d03d752f31cac84c98f78c42671bd606')
assert sha(p.read('strong_241.tsv'))=='3a879e0ab12573a191182fa35f4ed6cbdcf3be7bb18e17e3fa0982ee47c0a65e'
panel=tab(p,'strong_241.tsv');assert len(panel)==241 and panel.gene_id.is_unique
ecm=set(tab(p,'reactome_all_terms.tsv').loc[lambda x:x.pathway_id=='R-HSA-1474244','overlap_symbols'].iloc[0].split(';'));assert len(ecm)==16 and panel.donor_symbol.isin(ecm).sum()==16
z=zip_pin('glau_source_15859108727.zip','52d426864e531f2eb3b82adfadf057f04226b9b78e0022aae8e553d0a39a645e')
old=tab(z,'fixed50_membership.tsv').set_index('human_id');assert len(old)==50 and (old.release113_membership=='PASS').sum()==40 and set(old.index)<=set(panel.gene_id)
bgenes=tab(z,'tx2gene.tsv').gene_id.drop_duplicates();bn=ids(bgenes);assert len(bn)==24368 and bn.is_unique
h=P/'discovery_matrix/gene_lengthscaled_counts.tsv';assert sha(h.read_bytes())=='c46253d60b6160afe6823e15632dab457fda2e95e6a7973bd084192736001906'
hg=pd.read_csv(h,sep='\t',usecols=['gene_id'],dtype=str).gene_id;hn=ids(hg);assert len(hn)==41130 and hn.is_unique
H=set(hn);B=set(bn)
assert set(old.loc[old.release113_membership=='PASS'].index)<=H
records=[];names=set(raw.namelist())
for v in panel.itertuples():
 h=v.gene_id;s=v.donor_symbol
 r={'human_id':h,'symbol':s,'ECM16':s in ecm,'bovine_id':'','mapping_status':'HOLD','reason':'','source':'cached_failed_artifact_15909255028','homology_sha256':'','lookup_sha256':''}
 if h in old.index:
  o=old.loc[h];assert o.symbol==s
  r.update(bovine_id=o.bovine_id if pd.notna(o.bovine_id) else '',source='fixed50_artifact_15859108727')
  if o.release113_membership=='PASS':
   assert h in H and r['bovine_id'] in B
   r['mapping_status']='PASS'
  else:r['reason']='prior HOLD retained'
 else:
  a=f'rest/{h}_homology.json';b=f'rest/{h}_target.json'
  if a not in names:r['reason']='missing archived homology response'
  else:
   x=raw.read(a);r['homology_sha256']=sha(x);j=json.loads(x)
   hs=[v for t in j.get('data',[]) if t.get('id')==h for v in t.get('homologies',[]) if v.get('target',{}).get('species')=='bos_taurus']
   if len(hs)!=1 or hs[0].get('type')!='ortholog_one2one':r['reason']='not unique one-to-one'
   else:
    r['bovine_id']=hs[0]['target']['id']
    if b not in names:r['reason']='missing archived target response'
    else:
     x=raw.read(b);r['lookup_sha256']=sha(x);j=json.loads(x)
     if j.get('id')!=r['bovine_id'] or j.get('display_name','').upper()!=s.upper():r['reason']='target ID/symbol mismatch'
     elif h not in H or r['bovine_id'] not in B:r['reason']='release113 quantified gene absent'
     else:r['mapping_status']='PASS'
 records.append(r)
m=pd.DataFrame(records).set_index('human_id');assert len(m)==241
dup=m.loc[m.mapping_status=='PASS','bovine_id'].duplicated(False)
bad=dup.index[dup]
m.loc[bad,'mapping_status']='HOLD';m.loc[bad,'reason']='duplicate target in expanded panel'
assert m.loc[m.mapping_status=='PASS','bovine_id'].is_unique
# Join human results and all 14 previously calculated bovine average-effect models.
p=P/'glau_16h_official_5pair_verified_20261206.tsv.gz';assert sha(p.read_bytes())=='60727e3aedf74ad5706f2b73f32c315585f2285f5a014d919dc7b8b6f3ccd9d9'
d=pd.read_csv(p,sep='\t',index_col=0);d.index=d.index.str.split('.').str[0];assert len(d)==16052 and d.index.is_unique
core=(d.primary_FDR<.05)&(d.secondary_FDR<.05)&(d.primary_logFC*d.secondary_logFC>0)&d.all_LOO_FDR05_same_sign
same=core&d.fixed1438&(d.primary_logFC*d.discovery_logFC>0);assert (core.sum(),same.sum())==(612,155)
m=m.join(d[['primary_logFC','primary_FDR','discovery_logFC']],how='left');m['core612']=m.index.isin(d.index[core]);m['shared155']=m.index.isin(d.index[same])
z4=zip_pin('glau-bovine-pair-ql-original.zip','62bcb060099855f709eebfbb4a98e88dae0a4ff425492b5e6b6e52fc4ef783a9')
z5=zip_pin('glau-bovine-btm61-estimable-20261206.zip','a37b1ad9a26823e00dbf031e70b951e7cdc46650f4c9fb903442cb7f5481f053')
bids=m.bovine_id.where(m.mapping_status=='PASS','')
for contrast in ['avg','N']:
 for model in ['base','adjusted']:
  arr=[]
  for donor in ['full','BTM56','BTM61','BTM64','BTM73','BTM80','BTM81']:
   zz=z5 if donor=='BTM61' and model=='adjusted' else z4
   a=tab(zz,f'{donor}_{model}_{contrast}.tsv.gz').set_index('gene_id');a.index=a.index.str.split('.').str[0];assert len(a)==15201 and a.index.is_unique
   x=a.reindex(bids)[['logFC','FDR']].astype(float);x.index=m.index;arr.append(x)
  k=f'{contrast}_{model}'
  m[k+'_effect']=arr[0].logFC;m[k+'_FDR']=arr[0].FDR
  m[k+'_all7_dir']=np.all(np.column_stack([a.logFC*m.primary_logFC>0 for a in arr]),axis=1)
  m[k+'_all7_sig_dir']=np.all(np.column_stack([(a.logFC*m.primary_logFC>0)&(a.FDR<.05) for a in arr]),axis=1)
stats={}
for n,mask in [('fixed241',np.ones(len(m),bool)),('ECM16',m.ECM16),('shared155_in241',m.shared155),('core612_in241',m.core612)]:
 a=m.loc[mask];stats[n]={'panel_n':len(a),'mapped':int((a.mapping_status=='PASS').sum()),'contrasts':{}}
 for c in ['avg','N']:
  eligible=a.primary_logFC.notna()&a[c+'_base_effect'].notna()&a[c+'_adjusted_effect'].notna()
  q=a.loc[eligible]
  stats[n]['contrasts'][c]={'tested':len(q),'both_full_dir':int(((q[c+'_base_effect']*q.primary_logFC>0)&(q[c+'_adjusted_effect']*q.primary_logFC>0)).sum()),'all14_direction':int((q[c+'_base_all7_dir']&q[c+'_adjusted_all7_dir']).sum()),'all14_FDR_direction':int((q[c+'_base_all7_sig_dir']&q[c+'_adjusted_all7_sig_dir']).sum())}
tag='glau_bovine_cached_orthology_recovery_20261206'
ts=P/(tag+'.tsv');js=P/(tag+'.json');assert not ts.exists() and not js.exists()
m.to_csv(ts,sep='\t')
out={'scope':'Recovery of failed workflow cached release116 REST responses; versionless membership normalization only after collision-free check against release113 references. Original 50 unchanged except global duplicate target gate. No new REST queries. Fixed241 only, not complete 155 panel. Bovine unstranded conditional sensitivity; donor independence and contrast comparability unresolved.','failed_run':47464359100,'raw_artifact':15909255028,'raw_sha256':'5f1fe8182cd5b7db55c1bb2731078ce75a51e3cd1282c4c8229e34335db74f84','previous_mapped':40,'mapping_pass':int((m.mapping_status=='PASS').sum()),'new_pass':int(((m.mapping_status=='PASS')&(m.source=='cached_failed_artifact_15909255028')).sum()),'prior_pass_after_duplicate_gate':int(((m.mapping_status=='PASS')&(m.source=='fixed50_artifact_15859108727')).sum()),'hold_reasons':dict(collections.Counter(m.loc[m.mapping_status!='PASS','reason'])),'cached_homology':int(m.homology_sha256.ne('').sum()),'cached_lookup':int(m.lookup_sha256.ne('').sum()),'stats':stats,'detail_sha256':sha(ts.read_bytes())}
js.write_text(json.dumps(out,indent=2),encoding='utf8')
print('RESULT',json.dumps(out),flush=True);print('OUTPUT_SHA256',sha(js.read_bytes()),flush=True)

