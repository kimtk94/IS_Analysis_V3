import subprocess,hashlib,zipfile,io,json,gzip
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
P=Path.cwd()
def sha(b):return hashlib.sha256(b).hexdigest()
def get(i,h):
    p=P/f'glau_source_{i}.zip'
    b=p.read_bytes() if p.exists() else subprocess.check_output(['gh','api',f'repos/kimtk94/IS_Analysis_V3/actions/artifacts/{i}/zip'],timeout=100)
    assert sha(b)==h
    z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None
    if not p.exists():p.write_bytes(b)
    return z
def rd(z,n):return pd.read_csv(io.BytesIO(z.read(n)),sep='\t')
p=P/'glau_16h_official_5pair_verified_20261206.tsv.gz';assert sha(p.read_bytes())=='60727e3aedf74ad5706f2b73f32c315585f2285f5a014d919dc7b8b6f3ccd9d9'
d=pd.read_csv(p,sep='\t',index_col=0);d.index=d.index.str.split('.').str[0];assert d.index.is_unique and len(d)==16052
core=(d.primary_FDR<.05)&(d.secondary_FDR<.05)&(d.primary_logFC*d.secondary_logFC>0)&d.all_LOO_FDR05_same_sign
same=core&d.fixed1438&(d.primary_logFC*d.discovery_logFC>0)
opp=core&d.fixed1438&(d.primary_logFC*d.discovery_logFC<0)
assert (core.sum(),same.sum(),opp.sum())==(612,155,4)
# Authenticate original panel, exact frozen ECM16 membership.
z=get(14912728421,'5ad39d6fb293130492e66c713ff7d155d03d752f31cac84c98f78c42671bd606')
assert sha(z.read('strong_241.tsv'))=='3a879e0ab12573a191182fa35f4ed6cbdcf3be7bb18e17e3fa0982ee47c0a65e'
p241=rd(z,'strong_241.tsv');r=rd(z,'reactome_all_terms.tsv')
sy=set(r.loc[r.pathway_id=='R-HSA-1474244','overlap_symbols'].iloc[0].split(';'));assert len(sy)==16
ecm=p241[p241.donor_symbol.isin(sy)].copy();assert len(ecm)==16
ecm.gene_id=ecm.gene_id.str.split('.').str[0]
j=ecm.set_index('gene_id').join(d,how='left')
# Independent original three-source frozen table check.
z2=get(15939420897,'47a2c44444c292958d7195e5bf42df544b44b6a1fd8ac7f57cc9b36d263dcbe1')
q=rd(z2,'all_joint_genes.tsv');q=q[q.ECM16];q.id=q.id.str.split('.').str[0];assert len(q)==16 and set(q.id)==set(j.index) and q.all_three_same.sum()==13
j=j.join(q.set_index('id')[['discovery_lfc','iovs48h_lfc','gse301517_pc1','all_three_same']])
j['same_16h_frozen']=j.primary_logFC*j.donor_log2fc>0
j['all4_same']=j.all_three_same&j.same_16h_frozen
j['robust_16h']=j.index.isin(d.index[core])
j['shared155']=j.index.isin(d.index[same])
j['opposite4']=j.index.isin(d.index[opp])
em={'n':16,'tested':int(j.primary_FDR.notna().sum()),'primary_sig':int((j.primary_FDR<.05).sum()),'same_frozen':int(j.same_16h_frozen.sum()),'all4_same':int(j.all4_same.sum()),'robust612':int(j.robust_16h.sum()),'shared155':int(j.shared155.sum()),'opposite4':int(j.opposite4.sum())}
# Fixed original mapping 50 only, no repeated external queries; no claim full 155 mapping.
z3=get(15859108727,'52d426864e531f2eb3b82adfadf057f04226b9b78e0022aae8e553d0a39a645e')
m=rd(z3,'fixed50_membership.tsv');assert len(m)==50 and (m.release113_membership=='PASS').sum()==40
m=m[m.release113_membership=='PASS'].copy();m.human_id=m.human_id.str.split('.').str[0];m.bovine_id=m.bovine_id.str.split('.').str[0]
assert m.human_id.is_unique and m.bovine_id.is_unique
old=P/'glau-bovine-pair-ql-original.zip';assert sha(old.read_bytes())=='62bcb060099855f709eebfbb4a98e88dae0a4ff425492b5e6b6e52fc4ef783a9'
new=P/'glau-bovine-btm61-estimable-20261206.zip';assert sha(new.read_bytes())=='a37b1ad9a26823e00dbf031e70b951e7cdc46650f4c9fb903442cb7f5481f053'
zz=zipfile.ZipFile(old);zn=zipfile.ZipFile(new)
bov=m.set_index('human_id').join(d,how='left');bov['core612']=bov.index.isin(d.index[core]);bov['shared155']=bov.index.isin(d.index[same]);bov['ECM16']=bov.index.isin(j.index)
for model in ['base','adjusted']:
    arrays=[]
    for donor in ['full','BTM56','BTM61','BTM64','BTM73','BTM80','BTM81']:
        fn=f'{donor}_{model}_avg.tsv.gz';ar=pd.read_csv(io.BytesIO(gzip.decompress((zn if donor=='BTM61' and model=='adjusted' else zz).read(fn))),sep='\t').set_index('gene_id');ar.index=ar.index.str.split('.').str[0];assert len(ar)==15201 and ar.index.is_unique
        a=ar.reindex(bov.bovine_id);a.index=bov.index;arrays.append(a)
    b=bov.primary_logFC
    bov[model+'_full_effect']=arrays[0].logFC;bov[model+'_full_FDR']=arrays[0].FDR
    bov[model+'_all7_direction']=np.all(np.column_stack([a.logFC*b>0 for a in arrays]),axis=1)
    bov[model+'_all7_FDR_direction']=np.all(np.column_stack([(a.logFC*b>0)&(a.FDR<.05) for a in arrays]),axis=1)
bsummary={}
for k,mask in [('fixed50_mapped',np.ones(len(bov),bool)),('shared155',bov.shared155),('core612',bov.core612),('ECM16',bov.ECM16)]:
 a=bov.loc[mask];eligible=a.primary_logFC.notna()&a.base_full_effect.notna()&a.adjusted_full_effect.notna()
 bsummary[k]={'mapped':len(a),'both_tested':int(eligible.sum()),'both_full_direction':int(((a.base_full_effect*a.primary_logFC>0)&(a.adjusted_full_effect*a.primary_logFC>0)).sum()),'all14_direction':int((a.base_all7_direction&a.adjusted_all7_direction).sum()),'all14_FDR_direction':int((a.base_all7_FDR_direction&a.adjusted_all7_FDR_direction).sum())}
gmt=P/'discovery_pathway/analyzed_gene_sets.gmt.gz';assert sha(gmt.read_bytes())=='e1ee713ae77dca8d4a2751bcb4880dda5b34546c3740617a9d2d2af14c899210'
terms={}
with gzip.open(gmt,'rt',encoding='utf8') as f:
 for l in f:
  k,desc,*gs=l.rstrip('\n').split('\t')
  if k in ['GO:0007155','GO:0071345']:terms[k]=set(gs)
assert len(terms)==2
cr=P/'glau_16h_cross_evidence_20261206.json';assert sha(cr.read_bytes())=='8addeb84070a8b77cddad8bc55aec2e9f78f3dd0ebba7142754882cef981ec56'
cross=json.loads(cr.read_text());arr={v['gene_id']:v for v in cross['arrays']['shared155']['records']}
direction={}
for k,gs in terms.items():
 a=d.loc[sorted(gs&set(d.index[same]))]
 direction[k]={'n':len(a),'up':int((a.primary_logFC>0).sum()),'down':int((a.primary_logFC<0).sum()),'array_mapped':sum(g in arr for g in a.index),'all3_array':sum(arr.get(g,{}).get('all_study_means_same_16h',False) for g in a.index),'all7_array':sum(arr.get(g,{}).get('all7_units_same_16h',False) for g in a.index)}
tag='glau_16h_ecm16_bovine_direction_20261206'
files=[P/(tag+x) for x in ['.json','_ecm.tsv','_bovine.tsv']];assert not any(p.exists() for p in files)
j.to_csv(files[1],sep='\t');bov.to_csv(files[2],sep='\t')
out={'scope':'Exact original ECM16 and strong241 source digest verified. Fixed50 mapped subset only, 40 mapping PASS, not full shared155 orthology. Bovine unstranded sensitivity, unresolved orientation. All comparisons descriptive, no independent donor certification.','ECM16':em,'bovine':bsummary,'GO_direction':direction,'GO_overlap':len(terms['GO:0007155']&terms['GO:0071345']&set(d.index[same])),'files':{p.name:sha(p.read_bytes()) for p in files[1:]}}
files[0].write_text(json.dumps(out,indent=2),encoding='utf8')
print('RESULT',json.dumps(out),flush=True);print('OUTPUT_SHA256',sha(files[0].read_bytes()),flush=True)

