import subprocess,hashlib,zipfile,json,io,csv
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr
P=Path.cwd()
def sha(b):return hashlib.sha256(b).hexdigest()
pins={'SRR16961557':(15987496164,'c3abf011bc0a9f79c48e4e06c9dd99f6420f11ca51db021f50643895820a7e8d'),'SRR16961562':(15987252884,'74b87ec4ba36dc5277135866ac2033ad6a299cd2eb5f4f20b0405660a3b6a4b2')}
pre=json.loads((P/'glau_16h_source_preflight.json').read_text(encoding='utf8'))
pairs=[(k,v) for k,v in pre['pairs'].items() if {v[t]['run'] for t in ('ETH','DEX')}==set(pins)]
assert len(pairs)==1
pair,v=pairs[0]; frames={}; reports={}
for run,(aid,digest) in pins.items():
    b=subprocess.check_output(['gh','api',f'repos/kimtk94/IS_Analysis_V3/actions/artifacts/{aid}/zip'])
    assert sha(b)==digest
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        def read(name):
            n=[n for n in z.namelist() if n.split('/')[-1]==name];assert len(n)==1
            return z.read(n[0])
        q=json.loads(read('result.json')); assert q['run']==run and q['technical_status']=='TECHNICAL_PASS_SINGLE_RUN_TRANSCRIPT_QUANT'
        assert q['reference']['sha256']=='34f848e2dd9c2a4e30d6ff2c7918a3e06c51fe1716c1e955e71e0c36ce28d5ad' and q['index']['sha256']=='e69cabc41b41bba2a8c2b391ceba8bd4e8d11c62bf1c33cad4b7c66b97d0a952'
        assert .95<=q['paired_spot_fraction']<=1
        df=pd.read_csv(io.BytesIO(read('abundance.tsv')),sep='\t')
        assert len(df)==207133 and df.target_id.is_unique and np.isfinite(df.iloc[:,1:]).all().all() and (df.iloc[:,1:]>=0).all().all() and abs(df.tpm.sum()-1e6)<=200
        frames[run]=df.set_index('target_id')
        reports[run]={'artifact':aid,'sha256':digest,'paired_spot_fraction':q['paired_spot_fraction'],'quantification':q['quantification']}
    f=P/f'glau_16h_verified_{run}.zip'
    if f.exists():assert sha(f.read_bytes())==digest
    else:f.write_bytes(b)
a,b=[frames[v[t]['run']] for t in ('ETH','DEX')]
assert set(a.index)==set(b.index)
b=b.reindex(a.index); assert np.array_equal(a.length,b.length)
mp=pd.read_csv(P/'discovery_mapping'/'tx2gene.tsv',sep='\t',dtype=str)
print('mapping columns',list(mp.columns),'rows',len(mp))
assert len(mp.columns)>=2
mp=mp.iloc[:,:2];mp.columns=['target_id','gene_id']
assert mp.target_id.is_unique
joined=pd.DataFrame({'ETH':a.tpm,'DEX':b.tpm}).join(mp.set_index('target_id'),how='left')
assert joined.gene_id.notna().all()
g=joined.groupby('gene_id')[['ETH','DEX']].sum()
assert len(g)==41130
ql=pd.read_csv(P/'discovery_version_matched'/'reconstructed_ql.tsv',sep='\t')
assert len(ql)==17420 and ql.gene_id.is_unique and (ql.DEX_FDR<.05).sum()==1438
q=ql.set_index('gene_id').join(g,how='inner')
assert len(q)==17420
metrics={}
for pc in [.1,1,5]:
    effect=np.log2((q.DEX+pc)/(q.ETH+pc))
    for name,mask in [('all',np.ones(len(q),bool)),('fixed1438',q.DEX_FDR<.05)]:
        x=q.loc[mask,'DEX_logFC'];y=effect[mask]
        metrics[f'{name}|pc={pc}']={'n':len(x),'direction':int((x*y>0).sum()),'opposite':int((x*y<0).sum()),'zero':int((y==0).sum()),'rho':float(spearmanr(x,y).statistic)}
out={'scope':'Single isolate paired 16h transcript-only unstranded quantification; descriptive gene TPM sum log-ratios, no DE or donor-level inference. Comparison to archived 7-day QL fixed1438 is exploratory.','pair':pair,'reports':reports,'genes':len(g),'metrics':metrics,'mapping_sha256':sha((P/'discovery_mapping'/'tx2gene.tsv').read_bytes()),'ql_sha256':sha((P/'discovery_version_matched'/'reconstructed_ql.tsv').read_bytes())}
dest=P/'glau_16h_pilot_pair_verified_20261206.json';assert not dest.exists();dest.write_text(json.dumps(out,indent=2),encoding='utf8')
print(json.dumps(out));print('OUTPUT_SHA256',sha(dest.read_bytes()))

