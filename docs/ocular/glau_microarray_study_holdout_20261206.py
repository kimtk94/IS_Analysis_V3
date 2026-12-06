import gzip,json,re,hashlib,csv
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.stats import rankdata
P=Path(__file__).resolve().parent
src=P/'glau_microarray_genomewide_effects.json.gz'
panelstr=re.search(r"panelstr='([^']+)'",(P/'fixed82_microarray.py').read_text()).group(1)
assert hashlib.sha256(panelstr.encode()).hexdigest()=='ad7ec1de777781bfdb317154bf1b7b83ecccd67abd430cc9765faafd811d9d30'
panel={a:(int(b),int(c)) for a,b,c in (v.split(':') for v in panelstr.split(';'))}
assert len(panel)==82 and sum(v[1] for v in panel.values())==21
x=json.load(gzip.open(src,'rt'))
studies=['GSE16643','GSE124114','GSE65240_all_lots']
genes=sorted(set.intersection(*(set(x[s]) for s in studies)))
assert len(genes)==15965
units=[np.array([x[s][g] for g in genes],float) for s in studies]
assert [u.shape[1] for u in units]==[2,2,3] and all(np.isfinite(u).all() for u in units)
means=np.array([u.mean(axis=1) for u in units])
ranks=np.array([2*(rankdata(m)-.5)/len(genes)-1 for m in means])
group={'all':np.ones(len(genes),bool),'outside_fixed82':np.array([g not in panel for g in genes]),'fixed82':np.array([g in panel for g in genes]),'selected21':np.array([g in panel and panel[g][1] for g in genes]),'fixed82_nonselected':np.array([g in panel and not panel[g][1] for g in genes])}
def fold(h):
    t=[i for i in range(3) if i!=h]
    a,b=np.sign(means[t]); target=np.sign(means[h]); valid=target!=0
    consensus=np.where((a==b)&(a!=0),a,0)
    rankpred=np.sign(ranks[t].mean(axis=0))
    trainmajor=np.sign(np.sum(np.sign(means[t]),axis=0))
    out={}
    for name,mask in group.items():
        m=mask&valid; n=int(m.sum()); result={'eligible':n,'heldout_positive':int((m&(target>0)).sum()),'heldout_negative':int((m&(target<0)).sum())}
        for method,pred in [('training_study_consensus',consensus),('training_rank_average',rankpred)]:
            covered=m&(pred!=0); k=int(covered.sum()); correct=int((covered&(pred==target)).sum())
            full_units=int((covered&np.all(units[h]*pred[:,None]>0,axis=1)).sum())
            result[method]={'covered':k,'correct_mean_sign':correct,'correct_all_heldout_units':full_units,'accuracy':correct/k if k else None,'coverage':k/n if n else None}
        # Fixed direction is a reference, not a held-out prediction trained on these studies.
        fixed=np.array([panel.get(g,(0,0))[0] for g in genes])
        covered=m&(fixed!=0)
        result['fixed_reference']={'covered':int(covered.sum()),'correct_mean_sign':int((covered&(fixed==target)).sum())}
        out[name]=result
    return {'heldout':studies[h],'training':[studies[i] for i in t],'strata':out}
with ThreadPoolExecutor(max_workers=3) as pool: folds=list(pool.map(fold,range(3)))
out={'scope':'Post-hoc descriptive study-level holdout; panel ascertainment and donor/study independence unresolved. Not an independent replication, no p-values or FDR changes. Signed rank uses training genome-wide ranks only; agreement uses two training study means. Heldout mean and all heldout units reported separately.','input_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'panel_sha256':hashlib.sha256(panelstr.encode()).hexdigest(),'common_genes':len(genes),'folds':folds}
dest=P/'glau_microarray_study_holdout_20261206.json'
assert not dest.exists(), 'existing output; do not overwrite'
dest.write_text(json.dumps(out,indent=2),encoding='utf8')
print(json.dumps(out)); print('OUTPUT_SHA256',hashlib.sha256(dest.read_bytes()).hexdigest())
