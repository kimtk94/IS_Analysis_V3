# Post hoc localization precision from the #955 synthetic benchmark (2026-12-01)
Scientific HOLD. No observed GWAS fitting. Local actual artifact 15467387092 from run 46608557037, SHA256 de3535ea56505e5cb003e109f8f8676b98bd1ae179c122a38d8d61d2465b7f74, ZIP CRC PASS. 12800 unique rows, two methods per 6400 reference fits; 3200 distinct synthetic draws. Do not pool correlated pairs as independent evidence.

For nonnull scenarios, full recovery requires valid, converged, reported, and covered==ncausal. Joint recovery and candidate-set size thresholds (5,10,20) are descriptive post hoc endpoints, not modifications of the prospective screening gate. Precision=covered/union_size conditional on report; noncausal count=union_size-covered. Null false reporting separately assessed; no false-positive interpretation for empty set. High-PIP false calls are descriptive simulation errors, not calibrated real-data FDR.

| scenario | method | reported | full | median size among reports | mean precision among reports | full and size<=5 | full and size<=10 | full and size<=20 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| one4 | enumerated |744|744|60|.0193936|0|0|2|
| one4 | RSparsePro |950|922|13|.2201762|238|364|906|
| one8 | enumerated |1600|1600|47|.0215583|0|0|8|
| one8 | RSparsePro |1510|1464|6|.3656582|702|963|1462|
| two6 | enumerated |1600|1578|19|.1527907|104|264|860|
| two6 | RSparsePro |1505|1256|15|.1915555|129|287|865|

All denominators 1600 fits per method/scenario. Median noncausal candidates among successful fits: one4 59 vs 13; one8 46 vs 5; two6 17 vs 14 (enumerated vs RSparsePro).

| scenario | both recover | enum only | RSparsePro only | enum smaller/equal/larger among both | median paired size difference |
|---|---:|---:|---:|---|---:|
| one4 |628|116|294|0/0/628|44|
| one8 |1464|136|0|0/0/1464|41|
| two6 |1256|322|0|0/451/805|1|

High-PIP errors (false calls / all calls): null enum 0/0 (undefined), RSparsePro 2/2; one4 0/60 vs 0/114; one8 2/360 vs 4/384; two6 0/496 vs 3/525. Null report 0 vs 14. Not a method superiority claim; different reporting rules, model priors, and sets. Enumerator MAP exact 678/1600 one8, 209/1600 two6, even though MAP size correct 1584/1600 and 1588/1600 respectively. No cross-method MAP comparison possible. The coverage PASS does not demonstrate useful localization. No new simulation, no changed thresholds, no real LAS fitting, formal coloc, or independent replication. Further algorithm tuning should not replace independent data acquisition.

## Reproduction (Python/pandas)
```python
import zipfile,json,hashlib,pandas as pd
p='github-actions-artifact-15467387092.zip'
assert hashlib.sha256(open(p,'rb').read()).hexdigest()=='de3535ea56505e5cb003e109f8f8676b98bd1ae179c122a38d8d61d2465b7f74'
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    d=pd.DataFrame([json.loads(l) for l in z.read('replicates.jsonl').splitlines()])
key=['pop','truth','fit','scenario','rep']
assert len(d)==12800 and not d.duplicated(key+['method']).any()
assert d.groupby(key).size().eq(2).all()
d['full']=d.valid&d.converged&d.reported&(d.covered==d.ncausal)
d['precision']=d.covered/d.union_size.replace(0,float('nan'))
d['noncausal']=d.union_size-d.covered
for (s,m),g in d.groupby(['scenario','method']):
    a=g[g.reported]; f=g[g.full]
    print(s,m,len(a),len(f),a.union_size.median(),a.precision.mean(),f.noncausal.median(),[sum(f.union_size<=k) for k in (5,10,20)],g.false_high_pip.sum(),g.high_pip.sum())
    if m=='enumerated':
        print(g.map_exact.sum(),g.map_size.value_counts().to_dict())
for s in ['one4','one8','two6']:
    a=d[d.scenario==s]
    e=a[a.method=='enumerated'].set_index(key)
    r=a[a.method=='RSparsePro'].set_index(key).loc[e.index]
    both=e.full&r.full
    diff=e.union_size-r.union_size
    print(s,both.sum(),(e.full&~r.full).sum(),(r.full&~e.full).sum(),[(both&(diff<0)).sum(),(both&(diff==0)).sum(),(both&(diff>0)).sum()],diff[both].median())
```

Decision: retain prospective screening PASS for enumerator but localization precision remains unresolved; both real-data fine-mapping and formal colocalization HOLD. Fixed192/158/34 unchanged. No main merge, schedule change, external submission or other-worker edits. No new CI required for this local readback; Drive backup pending.