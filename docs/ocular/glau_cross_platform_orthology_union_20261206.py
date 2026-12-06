import json,hashlib,zipfile,io,gzip,collections
from pathlib import Path
import pandas as pd,numpy as np
P=Path.cwd()
def sha(b):return hashlib.sha256(b).hexdigest()
pins={15925464851:'2bcb29d4c24b8d11cf657dafad9c08f1647c83c1dc6e87af129db0770aaf0add',15920645610:'9454a53870e2d0373a0443d50ba65e698582726f5244e872433e11a22688b80e',15934929827:'ff0e2d13cf8e89dee3459cb3b1b81550a2eebe4639883771d06e9195a2b3ba35',15855358513:'d292013e6661c81e2ab6cdfbb06dd76a4bd3ee63d16d57166ccb311bf4522767',15847596776:'22937d68a45bbab41a061070a7bd43d6602bb218ecc475c3c73396301d5a8e12',15846848037:'3c25915bf044976ec68c1b304d7a194a1345af7ee4ed9e97146f541540ffc6e1'}
def pin(p,h):b=p.read_bytes();assert sha(b)==h,(p,sha(b));return b
def zp(p,h):z=zipfile.ZipFile(io.BytesIO(pin(p,h)));assert z.testzip() is None;return z
zs={i:zp(P/f'glau_source_{i}.zip',h) for i,h in pins.items()}
def table(z,n):return pd.read_csv(io.BytesIO(gzip.decompress(z.read(n)) if n.endswith('.gz') else z.read(n)),sep='\t')
prior=pd.read_csv(io.BytesIO(pin(P/'glau_bovine_cached_orthology_recovery_20261206.tsv','d764821d2bbd4fc6cf810f65e7167f108fedd98d2264627d7aa86ead649d2ca1')),sep='\t')
assert len(prior)==241 and (prior.mapping_status=='PASS').sum()==203
d=pd.read_csv(io.BytesIO(pin(P/'glau_16h_official_5pair_verified_20261206.tsv.gz','60727e3aedf74ad5706f2b73f32c315585f2285f5a014d919dc7b8b6f3ccd9d9')),sep='\t',compression='gzip',index_col=0);d.index=d.index.str.split('.').str[0];assert d.index.is_unique
core=(d.primary_FDR<.05)&(d.secondary_FDR<.05)&(d.primary_logFC*d.secondary_logFC>0)&d.all_LOO_FDR05_same_sign
same=core&d.fixed1438&(d.primary_logFC*d.discovery_logFC>0);assert (core.sum(),same.sum())==(612,155)
c=json.loads(pin(P/'glau_16h_cross_evidence_20261206.json','8addeb84070a8b77cddad8bc55aec2e9f78f3dd0ebba7142754882cef981ec56'))
array79={r['gene_id'] for r in c['arrays']['shared155']['records'] if r['all7_units_same_16h']};assert len(array79)==79
# Consolidate already accepted maps; do not promote any previously held 241 member.
srcs={'Fixed241':prior,'ECM47':table(zs[15925464851],'ecm47_all.tsv'),'PNAS67':pd.DataFrame(json.loads(zs[15934929827].read('mapping.json')))}
# Fixed82 result filenames may be nested. Use archived raw responses and exact existing symbol crosswalk, only where both responses and unique mappings agree.
cross=pd.read_csv(P/'glau_pinned_symbol_crosswalk.tsv',sep='\t',dtype=str).dropna(subset=['accepted_unique']);cross=cross[~cross.accepted_unique.duplicated(False)&~cross.symbol.duplicated(False)]
symbols=cross.set_index('accepted_unique').symbol.to_dict()
z=zs[15920645610];nn={Path(n).name:n for n in z.namelist()}
release=[json.loads(z.read(n)) for n in z.namelist() if Path(n).name in ('release_start.json','release_end.json')]
print('fixed82 release',release,'nonraw',[n for n in z.namelist() if not ('_homology.json' in n or '_target.json' in n)],flush=True)
# Fixed82 raw mapping used only if start/end release pins available.
rows=[]
if len(release)==2 and all(v=={'releases':[116]} for v in release):
 for n in nn:
  if not n.endswith('_homology.json'):continue
  h=n.split('_')[0];t=h+'_target.json'
  if t not in nn or h not in symbols:continue
  q=json.loads(z.read(nn[n]));hs=[x for a in q.get('data',[]) if a.get('id')==h for x in a.get('homologies',[]) if x.get('target',{}).get('species')=='bos_taurus']
  if len(hs)!=1 or hs[0].get('type')!='ortholog_one2one':continue
  b=hs[0]['target']['id'];target=json.loads(z.read(nn[t]))
  if target.get('id')==b and target.get('display_name','').upper()==symbols[h].upper():rows.append({'human_id':h,'bovine_id':b,'mapping_status':'PASS'})
if rows:srcs['Fixed82_raw']=pd.DataFrame(rows)
z3=zp(P/'glau_source_15859108727.zip','52d426864e531f2eb3b82adfadf057f04226b9b78e0022aae8e553d0a39a645e')
B=table(z3,'tx2gene.tsv').gene_id.drop_duplicates().str.split('.').str[0];assert len(B)==24368 and B.is_unique
B=set(B)
held=set(prior.loc[prior.mapping_status!='PASS','human_id'])
candidates=collections.defaultdict(list)
for name,a in srcs.items():
 for r in a[a.mapping_status=='PASS'].itertuples():
  h,b=r.human_id,r.bovine_id
  if h in d.index and b in B and h not in held:candidates[h].append((name,b))
records=[]
for h,items in sorted(candidates.items()):
 targets=set(b for n,b in items)
 if len(targets)==1:records.append({'human_id':h,'bovine_id':next(iter(targets)),'sources':';'.join(sorted({n for n,b in items})),'status':'PASS'})
 else:records.append({'human_id':h,'bovine_id':'','sources':str(items),'status':'HOLD_CONFLICT'})
m=pd.DataFrame(records).set_index('human_id')
dup=m.loc[m.status=='PASS','bovine_id'].duplicated(False);m.loc[dup.index[dup],'status']='HOLD_DUPLICATE'
m=m.join(d[['primary_logFC','primary_FDR','discovery_logFC']],how='left')
m['shared155']=m.index.isin(d.index[same]);m['core612']=m.index.isin(d.index[core]);m['array79']=m.index.isin(array79);m['previous241_pass']=m.index.isin(prior.loc[prior.mapping_status=='PASS','human_id'])
z4=zp(P/'glau-bovine-pair-ql-original.zip','62bcb060099855f709eebfbb4a98e88dae0a4ff425492b5e6b6e52fc4ef783a9');z5=zp(P/'glau-bovine-btm61-estimable-20261206.zip','a37b1ad9a26823e00dbf031e70b951e7cdc46650f4c9fb903442cb7f5481f053')
bids=m.bovine_id.where(m.status=='PASS','')
for contrast in ['avg','N']:
 for model in ['base','adjusted']:
  arr=[]
  for donor in ['full','BTM56','BTM61','BTM64','BTM73','BTM80','BTM81']:
   zz=z5 if donor=='BTM61' and model=='adjusted' else z4
   a=table(zz,f'{donor}_{model}_{contrast}.tsv.gz').set_index('gene_id');a.index=a.index.str.split('.').str[0];assert len(a)==15201 and a.index.is_unique
   x=a.reindex(bids)[['logFC','FDR']];x.index=m.index;arr.append(x)
  k=f'{contrast}_{model}';m[k+'_effect']=arr[0].logFC;m[k+'_FDR']=arr[0].FDR
  m[k+'_all7_dir']=np.all(np.column_stack([a.logFC*m.primary_logFC>0 for a in arr]),axis=1)
  m[k+'_all7_sig_dir']=np.all(np.column_stack([(a.logFC*m.primary_logFC>0)&(a.FDR<.05) for a in arr]),axis=1)
stats={}
for n,den,mask in [('shared155',155,m.shared155),('core612',612,m.core612),('array79',79,m.array79)]:
 a=m.loc[mask];stats[n]={'original_n':den,'mapped_pass':int((a.status=='PASS').sum()),'new_outside241_pass':int(((a.status=='PASS')&~a.previous241_pass).sum()),'contrasts':{}}
 for k in ['avg','N']:
  q=a.loc[(a.status=='PASS')&a[k+'_base_effect'].notna()&a[k+'_adjusted_effect'].notna()]
  stats[n]['contrasts'][k]={'tested':len(q),'all14_direction':int((q[k+'_base_all7_dir']&q[k+'_adjusted_all7_dir']).sum()),'all14_FDR_direction':int((q[k+'_base_all7_sig_dir']&q[k+'_adjusted_all7_sig_dir']).sum())}
# Quantify composition/selection asymmetry from three archived threshold analyses; not a new expression rerun.
p=json.loads(zs[15855358513].read('result.json'));e=json.loads(zs[15847596776].read('result.json'));co=json.loads(zs[15846848037].read('composition.json'))
assert all(q['scientific_status']=='HOLD' for q in [p,e,co])
assert p['libraries']==e['libraries']
recall=[]
for l in p['libraries']:
 for v in l['thresholds']:
  recall.append({'pool':l['pool'],'arm':l['arm'],'score':v['score'],'metadata_cells':v['metadata_cells'],'joined_cells':v['joined_cells'],'unmatched':v['metadata_cells']-v['joined_cells'],'recall':v['recall']})
gaps=[]
for pool in sorted({v['pool'] for v in recall}):
 for s in [.5,.75,.9]:
  a=[v for v in recall if v['pool']==pool and v['score']==s]
  assert len(a)==2
  dex=next(v for v in a if v['arm']=='dex');ctrl=next(v for v in a if v['arm']=='no-dex')
  gaps.append({'pool':pool,'score':s,'dex_minus_control_recall_pp':100*(dex['recall']-ctrl['recall']),'dex_unmatched':dex['unmatched'],'control_unmatched':ctrl['unmatched']})
comp={k:v['threshold_sensitivity'] for k,v in co['pools'].items()}
out={'scope':'Cached mapping union on fixed human tested genes; preserve prior 241 HOLD, conflict and duplicate-target gates; no new REST. All cross-species analyses descriptive. Single-cell threshold and barcode asymmetry computed from archived summary counts; no new cell-level analysis, donor independence unresolved.','sources':pins,'mapping_pass':int((m.status=='PASS').sum()),'mapping_conflict':int((m.status!='PASS').sum()),'source_rows':{k:len(a) for k,a in srcs.items()},'stats':stats,'sc_recall_gaps':gaps,'sc_composition':comp,'sc_keys':{'pool':list(p),'expression':list(e)},'sc_status':[p['technical_status'],e['technical_status'],co['technical_status']]}
tag='glau_cross_platform_orthology_union_20261206';ts=P/(tag+'.tsv');js=P/(tag+'.json');assert not ts.exists() and not js.exists()
m.to_csv(ts,sep='\t');out['detail_sha256']=sha(ts.read_bytes());js.write_text(json.dumps(out,indent=2),encoding='utf8')
print('RESULT',json.dumps(out),flush=True);print('OUTPUT_SHA256',sha(js.read_bytes()),flush=True)

