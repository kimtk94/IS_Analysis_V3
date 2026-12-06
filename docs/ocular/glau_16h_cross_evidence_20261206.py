import json,gzip,hashlib,re,os
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd
from scipy.stats import hypergeom,spearmanr
P=Path.cwd()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def pin(p,h):assert sha(p)==h,(str(p),sha(p));return p
d=pd.read_csv(pin(P/'glau_16h_official_5pair_verified_20261206.tsv.gz','60727e3aedf74ad5706f2b73f32c315585f2285f5a014d919dc7b8b6f3ccd9d9'),sep='\t',index_col=0)
assert len(d)==16052 and d.index.is_unique
d.index=d.index.str.split('.').str[0];assert d.index.is_unique
ref=pd.read_csv(pin(P/'discovery_version_matched/reconstructed_ql.tsv','aee2f6fff409c390bfc41911a589bd3e7944ecf3c9c32c8be97bef85154f486b'),sep='\t').set_index('gene_id');ref.index=ref.index.str.split('.').str[0];assert ref.index.is_unique
fixed=set(ref.index[ref.DEX_FDR<.05]);assert len(fixed)==1438
core=(d.primary_FDR<.05)&(d.secondary_FDR<.05)&(d.primary_logFC*d.secondary_logFC>0)&d.all_LOO_FDR05_same_sign
same=core&d.fixed1438&(d.primary_logFC*d.discovery_logFC>0);opp=core&d.fixed1438&(d.primary_logFC*d.discovery_logFC<0)
assert (core.sum(),same.sum(),opp.sum())==(612,155,4)
U=set(d.index)&set(ref.index);F=U&fixed
assert len(F)==1305
cross=P/'glau_pinned_symbol_crosswalk.tsv'
cm=pd.read_csv(cross,sep='\t',dtype=str).dropna(subset=['accepted_unique'])
cm=cm[~cm.accepted_unique.duplicated(False)&~cm.symbol.duplicated(False)]
sym=cm.set_index('accepted_unique').symbol.to_dict()
rev={v:k for k,v in sym.items()}
x=json.load(gzip.open(pin(P/'glau_microarray_genomewide_effects.json.gz','8f4bf23462f1b9afcabdd83472d4fb4d383fc15795b326ff2fd5fc80e23415c5'),'rt'))
studies=['GSE16643','GSE124114','GSE65240_all_lots']
sets={'robust612':set(d.index[core]),'shared155':set(d.index[same]),'opposite4':set(d.index[opp])}
s=re.search(r"panelstr='([^']+)'",(P/'fixed82_microarray.py').read_text(encoding='utf8')).group(1)
assert hashlib.sha256(s.encode()).hexdigest()=='ad7ec1de777781bfdb317154bf1b7b83ecccd67abd430cc9765faafd811d9d30'
panel={a:(int(b),int(c)) for a,b,c in (v.split(':') for v in s.split(';'))}
def arraycheck(name,gs):
    records=[]
    for g in sorted(gs):
        symbol=sym.get(g)
        if symbol is None or not all(symbol in x[k] for k in studies):continue
        direction=np.sign(d.at[g,'primary_logFC'])
        units=[z for k in studies for z in x[k][symbol]]
        means=[np.mean(x[k][symbol]) for k in studies]
        records.append({'gene_id':g,'symbol':symbol,'array_means':means,'all_study_means_same_16h':bool(np.all(np.array(means)*direction>0)),'all7_units_same_16h':bool(np.all(np.array(units)*direction>0))})
    return {'n':len(gs),'mapped_all3':len(records),'all3_mean_same':sum(v['all_study_means_same_16h'] for v in records),'all7_same':sum(v['all7_units_same_16h'] for v in records),'records':records}
def panelcheck(name,gs):
    eligible=gs&set(d.index);a=d.loc[sorted(eligible)]
    return {'n':len(gs),'tested':len(a),'primary_FDR05':int((a.primary_FDR<.05).sum()),'robust612':len(eligible&sets['robust612']),'shared155':len(eligible&sets['shared155']),'opposite4':len(eligible&sets['opposite4']),'same_discovery':int((a.primary_logFC*a.discovery_logFC>0).sum())}
# exact original 241 artifact file, no reconstruction of panel from current results
paths=list(Path(os.environ['TEMP']).glob('master-glau-fixed-panel*/**/strong_241.tsv'))
assert len(paths)==1,paths
p241=paths[0];p=pd.read_csv(p241,sep='\t');print('241 source',list(p.columns),len(p),sha(p241),flush=True)
assert len(p)==241
idcol=next((c for c in p.columns if p[c].astype(str).str.match(r'^ENSG\d+').all()),None)
panels={}
if idcol:
    gs=set(p[idcol].astype(str).str.split('.').str[0]);assert len(gs)==241
    panels['strong241']=panelcheck('strong241',gs)
else:
    print('241 HOLD no unique Ensembl column',flush=True)
for n,ss in [('fixed82',set(panel)),('selected21',{g for g,v in panel.items() if v[1]})]:
    z={rev[g] for g in ss if g in rev};panels[n]=panelcheck(n,z);panels[n]['original_panel_n']=len(ss)
gmt=pin(P/'discovery_pathway/analyzed_gene_sets.gmt.gz','e1ee713ae77dca8d4a2751bcb4880dda5b34546c3740617a9d2d2af14c899210')
terms={}
with gzip.open(gmt,'rt',encoding='utf8') as f:
    for line in f:
        t,desc,*gs=line.rstrip('\n').split('\t');assert t not in terms
        terms[t]=(desc,set(gs))
def bh(p):
    a=np.asarray(p);i=np.argsort(a);v=np.minimum.accumulate((a[i]*len(a)/np.arange(1,len(a)+1))[::-1])[::-1];out=np.empty(len(a));out[i]=np.minimum(v,1);return out
def ora(label,universe,gs):
    gs=gs&universe;N=len(universe);n=len(gs);records=[]
    for t,(desc,m) in terms.items():
        g=m&universe;k=len(g)
        if not 15<=k<=500:continue
        hit=g&gs;h=len(hit);pv=float(hypergeom.sf(h-1,N,k,n))
        records.append({'contrast':label,'term':t,'description':desc,'universe':N,'set_n':k,'query_n':n,'overlap':h,'p':pv,'genes':';'.join(sorted(hit))})
    for a,b in zip(records,bh([v['p'] for v in records])):a['FDR']=float(b)
    return records
# Nested discovery-DEG universe controls for prior discovery selection; genomewide common background is sensitivity.
jobs=[('shared155_vs_discovery_DEG',F,sets['shared155']),('shared155_vs_common',U,sets['shared155']),('robust612_vs_16h_tested',set(d.index),sets['robust612'])]
with ThreadPoolExecutor(max_workers=6) as e:
    fs=[e.submit(ora,*j) for j in jobs]; ar=[e.submit(arraycheck,n,g) for n,g in sets.items()]
    rr=[f.result() for f in fs]; aa=dict(zip(sets,[f.result() for f in ar]))
oraout={}
for j,r in zip(jobs,rr):
    sig=sorted([v for v in r if v['FDR']<.05],key=lambda v:v['FDR'])
    oraout[j[0]]={'tested_terms':len(r),'significant':len(sig),'top10':sig[:10]}
target=['GO:0030198','GO:0031012','GO:0005201','GO:0007155','GO:0007160']
ecm={t:panelcheck(t,terms[t][1]) for t in target if t in terms}
tag='glau_16h_cross_evidence_20261206'
detail=P/(tag+'_ora.tsv.gz');dest=P/(tag+'.json');assert not detail.exists() and not dest.exists()
pd.DataFrame(sum(rr,[])).to_csv(detail,sep='\t',index=False,compression={'method':'gzip','mtime':0})
out={'scope':'Post-hoc descriptive cross-platform signs and exploratory ORA using pinned archived GMT, term sizes 15-500, separate BH per contrast. Nested fixed discovery universe controls prior membership but not expression or gene correlation. Symbol crosswalk limited to unique existing mappings; no new aliases. 241 source locally read; independent original archive digest not certified here. ECM GO terms are not the fixed ECM16 panel. Donor independence and strandedness remain HOLD.','input_sha256':{p.name:sha(p) for p in [p241,cross,gmt]},'panels':panels,'ECM_GO':ecm,'arrays':aa,'ora':oraout,'opposite4':[{'gene_id':g,'symbol':sym.get(g),'discovery_logFC':float(d.at[g,'discovery_logFC']),'16h_logFC':float(d.at[g,'primary_logFC'])} for g in sorted(sets['opposite4'])],'detail_sha256':sha(detail)}
dest.write_text(json.dumps(out,indent=2,ensure_ascii=False),encoding='utf8')
print('RESULT',json.dumps({'panels':panels,'ECM_GO':ecm,'arrays':{k:{a:b for a,b in v.items() if a!='records'} for k,v in aa.items()},'ora':{k:{'tested_terms':v['tested_terms'],'significant':v['significant'],'top5':[{a:b for a,b in t.items() if a!='genes'} for t in v['top10'][:5]]} for k,v in oraout.items()},'opposite4':out['opposite4'],'detail_sha256':out['detail_sha256']},ensure_ascii=False),flush=True)
print('OUTPUT_SHA256',sha(dest),flush=True)

