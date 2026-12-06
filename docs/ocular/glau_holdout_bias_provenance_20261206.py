import json,gzip,hashlib,re,csv,subprocess,base64
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.stats import rankdata
P=Path.cwd()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
src=P/'glau_microarray_genomewide_effects.json.gz'
assert sha(src)=='8f4bf23462f1b9afcabdd83472d4fb4d383fc15795b326ff2fd5fc80e23415c5'
s=re.search(r"panelstr='([^']+)'",(P/'fixed82_microarray.py').read_text()).group(1)
assert hashlib.sha256(s.encode()).hexdigest()=='ad7ec1de777781bfdb317154bf1b7b83ecccd67abd430cc9765faafd811d9d30'
panel={a:(int(b),int(c)) for a,b,c in (v.split(':') for v in s.split(';'))}
x=json.load(gzip.open(src,'rt')); studies=['GSE16643','GSE124114','GSE65240_all_lots']
genes=sorted(set.intersection(*(set(x[k]) for k in studies)));assert len(genes)==15965
u=[np.array([x[k][g] for g in genes]) for k in studies];m=np.array([v.mean(1) for v in u])
r=np.array([2*(rankdata(v)-.5)/len(v)-1 for v in m])
groups={'all':np.ones(len(genes),bool),'outside_fixed82':np.array([g not in panel for g in genes]),'fixed82':np.array([g in panel for g in genes]),'selected21':np.array([g in panel and panel[g][1] for g in genes])}
def evalpred(p,y,mask):
    pos=mask&(y>0);neg=mask&(y<0);cov=mask&(y!=0)&(p!=0)
    def ratio(a,b):return float(a/b) if b else None
    tp=int((pos&(p>0)).sum());tn=int((neg&(p<0)).sum())
    pc=int((pos&(p!=0)).sum());nc=int((neg&(p!=0)).sum())
    pr=ratio(tp,pc);nr=ratio(tn,nc)
    return dict(n_pos=int(pos.sum()),n_neg=int(neg.sum()),tp=tp,tn=tn,covered_pos=pc,covered_neg=nc,coverage=ratio(cov.sum(),pos.sum()+neg.sum()),accuracy=ratio(tp+tn,cov.sum()),balanced_conditional=(pr+nr)/2 if pr is not None and nr is not None else None,balanced_abstentions_as_errors=(ratio(tp,pos.sum())+ratio(tn,neg.sum()))/2 if pos.any() and neg.any() else None)
def fold(h):
    t=[i for i in range(3) if i!=h];a,b=np.sign(m[t]); consensus=np.where(a==b,a,0)
    # Strict training-unit unanimity avoids treating multiple isolates as independent donors.
    vv=np.concatenate([u[i] for i in t],axis=1)
    strict=np.where((vv>0).all(1),1,np.where((vv<0).all(1),-1,0))
    rank=np.sign(r[t].mean(0));major=np.full(len(genes),np.sign(np.sign(m[t]).sum()))
    methods={'study_consensus':consensus,'rank_average':rank,'unit_unanimity':strict,'training_majority_constant':major}
    return {'heldout':studies[h],'groups':{g:{k:evalpred(p,np.sign(m[h]),mask) for k,p in methods.items()} for g,mask in groups.items()}}
def header(p):
    rows={}
    with gzip.open(p,'rt',encoding='utf8',errors='replace') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'):break
            if line.startswith(('!Series_geo_accession','!Series_pubmed_id','!Series_overall_design','!Sample_title','!Sample_geo_accession','!Sample_characteristics_ch1')):
                a=next(csv.reader([line],delimiter='\t'));rows.setdefault(a[0],[]).append(a[1:])
    # only public GEO metadata, no clinical individual identifying fields
    ids=rows.get('!Sample_geo_accession',[[]])[0]
    titles=rows.get('!Sample_title',[[]])[0]
    assert len(ids)==len(titles) and len(set(ids))==len(ids)
    return {'file':p.name,'sha256':sha(p),'gsm_count':len(ids),'gsm':ids,'titles':titles,'pubmed':rows.get('!Series_pubmed_id',[]),'design':rows.get('!Series_overall_design',[])}
with ThreadPoolExecutor(max_workers=7) as e:
    fs=[e.submit(fold,h) for h in range(3)]
    ms=[e.submit(header,p) for p in sorted(P.glob('GSE*_series_matrix.txt.gz'))]
    folds=[f.result() for f in fs]; meta=[f.result() for f in ms]
assert len(meta)==4
overlap=[{'a':a['file'],'b':b['file'],'shared_gsm':sorted(set(a['gsm'])&set(b['gsm']))} for i,a in enumerate(meta) for b in meta[i+1:]]
out={'input_sha256':sha(src),'panel_sha256':hashlib.sha256(s.encode()).hexdigest(),'scope':'Post-hoc descriptive gene-level directional scores, not biological replication. Training rank and sign consensus reuse fixed prior definitions. Unanimity excludes uncertain training directions, with abstention penalty reported. GSM nonoverlap is not donor nonoverlap. GSE124114 GEO series states TM-4 and TM-2 from same donor; GSE313736 public samples GSM9373291 and GSM9373293 describe pre-treatment donor pooling, not donor-level replicates.','source_urls':['https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124114','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9373291','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9373293'],'folds':folds,'metadata':meta,'gsm_overlap':overlap}
dest=P/'glau_holdout_bias_provenance_20261206.json'
assert not dest.exists()
dest.write_text(json.dumps(out,indent=2,ensure_ascii=False),encoding='utf8')
print('SHA',sha(dest))
for f in folds:
    print(f['heldout'])
    for g in ['all','fixed82','selected21']:
        print(g,[(k,round(v['balanced_conditional'],4) if v['balanced_conditional'] is not None else None,round(v['balanced_abstentions_as_errors'],4),round(v['coverage'],4)) for k,v in f['groups'][g].items()])
for a in meta:print(a['file'],a['gsm_count'],a['design'],a['titles'])
print('GSM overlaps',[(v['a'],v['b'],len(v['shared_gsm'])) for v in overlap])

