import subprocess,hashlib,zipfile,io,json
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr
P=Path.cwd()
def sha(b):return hashlib.sha256(b).hexdigest()
aid=15991043220; digest='4e444c2612f2439315a6b139d48956e797c527140b74cf0c8930fe68a445a526'
f=P/'glau_16h_official_4pair_ql_15991043220.zip'
b=f.read_bytes() if f.exists() else subprocess.check_output(['gh','api',f'repos/kimtk94/IS_Analysis_V3/actions/artifacts/{aid}/zip'],timeout=100)
assert sha(b)==digest
with zipfile.ZipFile(io.BytesIO(b)) as z:
    assert z.testzip() is None
    def rd(n):
        a=[x for x in z.namelist() if x.split('/')[-1]==n];assert len(a)==1,(n,z.namelist())
        return z.read(a[0])
    def df(n):return pd.read_csv(io.BytesIO(rd(n)),sep='\t')
    summary=df('summary.tsv'); overlap=df('model_overlap.tsv')
    print('SUMMARY',summary.to_json(orient='records'),flush=True);print('OVERLAP',overlap.to_json(orient='records'),flush=True)
    print('SESSION',rd('sessionInfo.txt').decode(),flush=True)
    mat=df('lengthScaledTPM.tsv').set_index('gene_id')
    filt=df('filter.tsv').set_index('gene_id')
    pins=json.loads(rd('source_manifest.json'))
    pyj=json.loads((P/'glau_16h_4pair_model_sensitivity_20261206.json').read_text())
    assert len(pins)==8 and [v['run'] for v in pins]==pyj['paired_runs']
    for v in pins:
        assert pyj['runs'][v['run']]['sha256']==v['sha256']
    p=P/'glau_16h_4pair_model_sensitivity_20261206_lengthscaled.tsv.gz'
    assert sha(p.read_bytes())==pyj['files'][p.name]
    pymat=pd.read_csv(p,sep='\t',index_col=0)
    assert mat.shape==pymat.shape==(41130,8) and set(mat.index)==set(pymat.index) and set(mat.columns)==set(pymat.columns)
    pymat=pymat.reindex(index=mat.index,columns=mat.columns)
    assert np.isfinite(mat.to_numpy()).all() and (mat.to_numpy()>=0).all()
    diff=np.abs(mat.to_numpy()-pymat.to_numpy())
    cm={'max_abs_difference':float(diff.max()),'median_abs_difference':float(np.median(diff)),'cells_close_rtol1e-5_atol1e-6':int(np.isclose(mat,pymat,rtol=1e-5,atol=1e-6).sum()),'cells':int(mat.size),'library_sum_relative_difference':{k:float(abs(mat[k].sum()-pymat[k].sum())/mat[k].sum()) for k in mat}}
    qp=P/'discovery_version_matched'/'reconstructed_ql.tsv'
    assert sha(qp.read_bytes())=='aee2f6fff409c390bfc41911a589bd3e7944ecf3c9c32c8be97bef85154f486b'
    ref=pd.read_csv(qp,sep='\t').set_index('gene_id')
    assert len(ref)==17420 and (ref.DEX_FDR<.05).sum()==1438
    pp=P/'glau_16h_4pair_model_sensitivity_20261206.tsv.gz'
    assert sha(pp.read_bytes())==pyj['files'][pp.name]
    py=pd.read_csv(pp,sep='\t',index_col=0)
    models={}; tables={}
    for model in ['lengthScaledTPM','scaledTPM']:
        a=df(model+'_QL.tsv').set_index('gene_id')
        assert a.index.is_unique and np.isfinite(a[['logFC','PValue','FDR']]).all().all()
        assert ((a.FDR>=0)&(a.FDR<=1)).all()
        assert set(a.index)==set(filt.index[filt.tested])
        x=a.join(ref[['DEX_logFC','DEX_FDR']],how='inner')
        sig=a.FDR<.05
        fixed=x[x.DEX_FDR<.05]
        y=a.join(py[['lengthscaled_logCPM_pc1_effect','lengthscaled_logCPM_pc1_FDR','tested']],how='inner')
        y=y[y.tested]
        models[model]={'tested':len(a),'FDR05':int(sig.sum()),'up':int((sig&(a.logFC>0)).sum()),'down':int((sig&(a.logFC<0)).sum()),'fixed1438_tested':len(fixed),'fixed1438_same_direction':int((fixed.logFC*fixed.DEX_logFC>0).sum()),'fixed1438_FDR05_same_direction':int(((fixed.FDR<.05)&(fixed.logFC*fixed.DEX_logFC>0)).sum()),'fixed1438_FDR05_opposite':int(((fixed.FDR<.05)&(fixed.logFC*fixed.DEX_logFC<0)).sum()),'python_common_tested':len(y),'python_effect_rho':float(spearmanr(y.logFC,y.lengthscaled_logCPM_pc1_effect).statistic),'python_same_direction':int((y.logFC*y.lengthscaled_logCPM_pc1_effect>0).sum())}
        tables[model]=a
    a,b2=[tables[k] for k in ['lengthScaledTPM','scaledTPM']]
    assert a.index.equals(b2.index) or set(a.index)==set(b2.index)
    j=a.join(b2,lsuffix='_a',rsuffix='_b')
    both=(j.FDR_a<.05)&(j.FDR_b<.05)
    compare={'shared_tested':len(j),'both_FDR05':int(both.sum()),'both_FDR05_same_direction':int((both&(j.logFC_a*j.logFC_b>0)).sum()),'length_only':int(((j.FDR_a<.05)&(j.FDR_b>=.05)).sum()),'scaled_only':int(((j.FDR_b<.05)&(j.FDR_a>=.05)).sum()),'rho':float(spearmanr(j.logFC_a,j.logFC_b).statistic)}
    out={'scope':'Verified official four-pair exploratory QL artifact, no donor-level certification. Matrix comparison to prior Python estimated counts on identical eight libraries; model comparisons on intersection only. No threshold changes.','run':47658081642,'artifact':aid,'artifact_sha256':digest,'summary':summary.to_dict(orient='records'),'matrix_compare':cm,'models':models,'model_compare':compare,'session':rd('sessionInfo.txt').decode(),'files':{n:sha(z.read(n)) for n in z.namelist() if not n.endswith('/')}}
if not f.exists():f.write_bytes(b)
dest=P/'glau_16h_official_4pair_verified_20261206.json';assert not dest.exists();dest.write_text(json.dumps(out,indent=2),encoding='utf8')
print('RESULT',json.dumps({k:out[k] for k in ['matrix_compare','models','model_compare']}),flush=True);print('OUTPUT_SHA256',sha(dest.read_bytes()),flush=True)

