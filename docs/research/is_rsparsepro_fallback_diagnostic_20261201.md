# RSparsePro reference-LD calibration: post hoc failure decomposition
Scientific HOLD. No observed GWAS fitting. Source PR #948, run 46603511033, artifact 15465705380, SHA256 9af3e0567029ceb7d91ae33cec643dadc4ab8766f48a553c838d1aa32e81d24b. Local ZIP CRC passed; all 6400 records independently reconstructed by intersection of true causal indices and union of reported sets; exact parity. Pair keys: population, truth reference, scenario, replicate; 3200 matched/mismatched pairs with identical causal indices.

## Results
| Scenario | Fits | Fallback | Full union coverage |
|---|---:|---:|---:|
| null |1600|1600|not applicable|
| one4 |1600|1600|942|
| one8 |1600|1593|1472|
| two6 |1600|304|1253|

Two6: no fallback 1235/1296 full union coverage; fallback 18/304. Of 347 union failures, 286 involved fallback (82.42%); 61 without fallback. Among fallback failures: 99 empty sets, 4 one set with zero causal indices, 183 one set with one causal index. All 18 full-coverage fallback cases contain both causal indices in the same set. Distinct-set recovery 1235/1600 (77.1875%), versus union coverage 1253/1600 (78.3125%). This is a stricter descriptive endpoint, not a revised prospective gate.
All fits ultimately converged, 128 initial K=3 fits failed convergence; 302/304 two6 fallback fits initially converged. 5097 total fallback, 71 traces ever used positive vare. Code inspection: adaptive_train can fall back when fewer than two effect groups survive and ordered, or vare exceeds varemax. Trace alone does not identify exact branch for every fit. Fallback is endogenous; no causal effect claimed.
Two6 matched 625/800; mismatched 628/800. Paired loss 5, gain 8; exact McNemar p=0.5810546875 (descriptive, no equivalence claim). Credible-set membership changes in 109/800 pairs after sorting variants within sets and sorting sets, ignoring order. One8 membership changes 2/800; null and one4 zero. Reference releases overlap in individuals; only 60 anchor-centered variants and synthetic Z. No general conclusion about LD mismatch.
## Reproduction (Python standard library)
```python
import hashlib, json, zipfile
from collections import Counter
from math import comb
from itertools import permutations
p = "github-actions-artifact-15465705380.zip"
assert hashlib.sha256(open(p,"rb").read()).hexdigest() == "9af3e0567029ceb7d91ae33cec643dadc4ab8766f48a553c838d1aa32e81d24b"
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    rows = [json.loads(s) for s in z.read("replicates.jsonl").splitlines()]
assert len(rows) == 6400
def full(r):
    return len(set(r["causal"]) & {v for s in r["sets"] for v in s}) == r["ncausal"]
def canonical(r):
    return tuple(sorted(tuple(sorted(s)) for s in r["sets"]))
assert all(len(set(r["causal"]) & {v for s in r["sets"] for v in s}) == r["covered"] for r in rows)
assert len({(r["pop"],r["truth"],r["fit"],r["scenario"],r["rep"]) for r in rows}) == 6400
two = [r for r in rows if r["scenario"] == "two6"]
def separated(r):
    a,b = r["causal"]
    return any(a in s and b in t for s,t in permutations(r["sets"],2))
print(Counter((r["fallback"],full(r),separated(r)) for r in two))
print("initial_nonconvergence",sum(not r["trace"][0][2] for r in rows))
print("positive_vare",sum(any(t[1]>0 for t in r["trace"]) for r in rows))
def key(r): return (r["pop"],r["truth"],r["scenario"],r["rep"])
m = {key(r):r for r in rows if r["truth"] == r["fit"]}
x = {key(r):r for r in rows if r["truth"] != r["fit"]}
assert m.keys() == x.keys() and len(m)==3200
assert all(m[k]["causal"] == x[k]["causal"] for k in m)
ks = [k for k in m if k[2]=="two6"]
loss = sum(full(m[k]) and not full(x[k]) for k in ks)
gain = sum(not full(m[k]) and full(x[k]) for k in ks)
print(loss,gain,min(1,2*sum(comb(loss+gain,i) for i in range(min(loss,gain)+1))/2**(loss+gain)))
print(Counter(k[2] for k in m if canonical(m[k]) != canonical(x[k])))
```
## Decision
Maintain original prospective gate and Scientific HOLD. Do not disable fallback or tune on this sample to obtain a PASS. A prospectively specified comparator on a distinct simulation sample, with per-signal recovery and false discoveries, is needed before real LAS multi-signal fitting. Prioritize independent phenotype-compatible EAS replication and official QTL event availability. No main merge, schedules, external submission, or other worker changes.
