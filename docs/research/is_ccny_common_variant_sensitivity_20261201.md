# QTD000140 common-variant sensitivity (2026-12-01)
Scientific HOLD. Fixed192/158 and 34 HOLD unchanged. Actual five downloaded ZIP files SHA256 and CRC verified:
- #885 15435379921 9b17c635bdbd54e3791ae513d69e6f1d2a6ca0fb35503a4becaf585eb6142063
- #913 15451576496 2e11c28c2e1bfab8ad6df602b5139b6c2991d43a2fcdcf91220c8b496d39b3bd
- #931 15456086574 004bbd5c2c6781c81727e7edc4ca4aa7b213f9c177fbb1fa236ce3d301329998
- #933 15456057898 6e9e6cfba20ebf5c7273039fce98e7ebd19d98c02364f3648a6bbe11194313ca
- #935 15456024332 770402d3d1c766029e268ed4bee21afcca29676c0592e6819dec93ea94cecd9c

## Official source readback
#885 records complete source reads: CS 1,060,763 compressed bytes, 46,010 rows; LBF 546,864,690 compressed bytes, 14,416,256 rows. Two exact event subsets 5899+6219 LBF rows, 64 CS alias rows = 55 unique event-variant keys. #913 exact empirical LBF1 CS reconstruction 44/44 and 11/11, not authoritative signal-index mapping. No repeated publisher download.
#935 actual installed coloc version is 6.0.3, not 6.0.1 as original PR title suggests; verified audit/DESCRIPTION/install status. Manuscript v4 already correctly states 6.0.3. 54 internal scenarios, 18 public default controls, maximum parity error 6.8834e-15.

## New strict common-key analysis
| Event/gene | LBF N | Common | EAS only | EUR only | Neither | Common CS/total | Common normalized exp(LBF1) mass |
|---|---:|---:|---:|---:|---:|---:|---:|
| 10:35316409:35335928:clu_48285_- / ENSG00000271335 |5899|2289|297|787|2526|36/44|0.7011649848709168|
| 10:35566185:35569054:clu_22991_+ / ENSG00000108100 |6219|2480|322|751|2666|9/11|0.9015490863696258|

CCNY-AS1 EAS-only/EUR-only/neither descriptive LBF1 mass 0.000580435/0.000143241/0.298111340. CCNY corresponding 0.000327260/0.000000991/0.098122662. No observed CS variants lost when restricting to common keys; all ten missing CS event-variant keys absent in both strict sets. Normalized exp(LBF1) weights are descriptive, not marginal PIP or calibrated posterior.
All three anchors outside both CSs. rs2767060 nominal coronary sQTL P=.023022 CCNY-AS1, .332764 CCNY; rs994544 .427621 and .019894 respectively. These do not establish shared causal variants. Same QTL data used across ancestry GWAS; not EAS QTL replication.

## CCNY matched-set conditional ABF
Same 54 prior/scale scenarios as #935; replay original ancestry-specific H4 with max absolute error 4.44e-16. Then restrict each to identical 2480 strict keys instead of EAS 2802 / EUR 3231. Baseline (sdY assumed .829832..., GWAS prior SD .2, p1=p2=1e-4, p12=1e-5): EAS original .000583493, common approximately .000594; EUR original .015948274, common approximately .017050. Max H4 EAS .031004392 to .03168172265290336; EUR .127336854 to .13756575285449824. Paired absolute change max .0006773308057289595 EAS, .010228899145572234 EUR. Zero of 54 common scenarios >= .8. Different retained sets alone do not explain low conditional H4 within this model; no formal PP.H4, negative causal exclusion, or direct H4 contrast test. Assumed QTL scale, one causal variant per trait, priors, incomplete coverage, ancestry portability and independence of likelihoods are unresolved.

## Reproduction snippet (locally executed computation; not a new CI)
Place five pinned GitHub artifact ZIPs in working directory.
```python
import pandas as pd, numpy as np, zipfile
from scipy.special import logsumexp
def z(i): return zipfile.ZipFile(f'github-actions-artifact-{i}.zip')
l=pd.read_csv(z(15435379921).open('lbf_events.tsv'),sep='\t')
c=pd.read_csv(z(15435379921).open('credible_sets.tsv'),sep='\t')
g=pd.read_csv(z(15456086574).open('ancestry_specific_nominal_grid.tsv'),sep='\t')
p=pd.read_csv(z(15456024332).open('ccny_R_coloc_parity.tsv'),sep='\t')
for e,a in l.groupby('molecular_trait_id'):
    a=a.copy()
    a['w']=np.exp(a.lbf_variable1-a.lbf_variable1.max())
    a.w/=a.w.sum()
    cs=set(c[c.molecular_trait_id==e].variant)
    es=set(g[(g.event==e)&(g.study=='EAS_LAS')].variant)
    us=set(g[(g.event==e)&(g.study=='EUR_LAS')].variant)
    for label,k in [('common',es&us),('EAS-only',es-us),('EUR-only',us-es),('neither',set(a.variant)-(es|us))]:
        print(e,label,len(k),a[a.variant.isin(k)].w.sum(),len(cs&k))
a=g[g.event=='10:35566185:35569054:clu_22991_+']
common=set(a[a.study=='EAS_LAS'].variant)&set(a[a.study=='EUR_LAS'].variant)
assert len(common)==2480
def abf(b,se,w):
    v=se**2
    return .5*(np.log(v/(v+w))+(w/(v+w))*(b/se)**2)
def h4(t,r):
    A=abf(t.gwas_beta_qtl_ALT,t.gwas_se,r.gwas_prior_sd**2)
    B=abf(t.qtl_beta_source,t.qtl_se,(.15*r.assumed_qtl_sd)**2)
    l1,l2,l12=logsumexp(A),logsumexp(B),logsumexp(A+B)
    h=np.array([0,np.log(r.p1)+l1,np.log(r.p2)+l2,np.log(r.p1*r.p2)+l1+l2+np.log1p(-np.exp(l12-l1-l2)),np.log(r.p12)+l12])
    return np.exp(h[-1]-logsumexp(h))
for k,b in a.groupby('study'):
    out=[]
    for r in p[p.study==k].itertuples():
        old=h4(b,r); new=h4(b[b.variant.isin(common)],r)
        out.append((r.conditional_H4,old,new))
    o=np.array(out)
    assert len(o)==27 and np.max(abs(o[:,0]-o[:,1]))<1e-12
    print(k, np.max(o,axis=0), np.max(abs(o[:,1]-o[:,2])),sum(o[:,2]>=.8))
```

## Decision
No new GWAS association, ancestry-matched QTL or formal multi-signal coloc. Keep #948/949 fine-mapping gate HOLD; #950 independent LAS replication protocol remains proposed. No new CI, main merge, schedule change, external contact or other-worker edits. Next integrate these results and caveats into a new version of the manuscript without overwriting v4.
