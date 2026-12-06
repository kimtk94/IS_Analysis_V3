# Bovine orientation design precision sensitivity — 2026-12-06

Source: PR #1056, docs/ocular/BOVINE_STRAND_ORIENTATION_ADJUDICATION_20261206.md, verified blob b8362dc0fb3a665cca51c921884c7a190092e2d9. No new reads or expression fit. New paired-difference OLS design analysis using 12 observed run diagnostics, 6 strain pairs. This is not a claim that the archived adjusted edgeR formula is identical.

Define each response as DEX minus EtOH for a strain, with separate NR and R intercepts. Compare no orientation terms, two within-pair FR/RF indicator differences (mixed reference), and one within-pair FR/(FR+RF) difference. Assume common independent paired residual variance for design variance only. Contrast average=(NR+R)/2 and interaction=R-NR. No p values on expression or model selection.

| model | rank | residual df | condition number | average var / sigma^2 | interaction var / sigma^2 | average variance ratio | interaction variance ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| base | 2 | 4 | 1 | .1666666667 | .6666666667 | 1 | 1 |
| class | 4 | 2 | 5.4157968346 | .2142857143 | 1.4285714286 | 1.2857142857 | 2.1428571429 |
| continuous | 3 | 3 | 1.6524442490 | .1705091892 | .8006785912 | 1.0230551354 | 1.2010178868 |

Nominal t interval halfwidth per unit residual SD (average, interaction): base (1.133479,2.266958); class (1.991741,5.142654); continuous (1.314120,2.847673). Not empirical gene-specific CIs or edgeR QL power.

Leave-one-strain-out: base full rank 6/6, class full rank 5/6 (BTM61 omission rank 3/4), continuous full rank 6/6. Average and interaction contrasts remain estimable in all 18 reduced designs, checked by row-space projection. Rank deficiency concerns the orientation nuisance parameters, not loss of both treatment contrasts. No expression outcomes or selection involved.

## Reproduce
Python NumPy/SciPy; independently executed locally. Values transcribed from the source table above; use source blob to review them. FR then RF for each arm.
```python
import numpy as np
from scipy.stats import t
pairs=[
 ('56','R',(43155,41663,'mixed'),(41231,42543,'mixed')),
 ('61','R',(41980,43162,'mixed'),(2408,81629,'RF')),
 ('64','R',(2401,83448,'RF'),(83179,2221,'FR')),
 ('73','N',(80966,2251,'FR'),(2210,81560,'RF')),
 ('80','N',(81070,2510,'FR'),(82757,2201,'FR')),
 ('81','N',(41632,43053,'mixed'),(42001,43224,'mixed'))]
base=np.array([[int(g=='N'),int(g=='R')] for _,g,_,_ in pairs])
delta=np.array([[int(d[2]==c)-int(e[2]==c) for c in ['FR','RF']] for _,g,d,e in pairs])
frac=np.array([d[0]/(d[0]+d[1])-e[0]/(e[0]+e[1]) for _,g,d,e in pairs])
for name,x in [('base',base),('class',np.column_stack([base,delta])),('continuous',np.column_stack([base,frac]))]:
    rank=np.linalg.matrix_rank(x)
    cov=np.linalg.inv(x.T@x)
    print(name,rank,6-rank,np.linalg.cond(x))
    for label,cc in [('average',[.5,.5]),('interaction',[-1,1])]:
        c=np.pad(cc,(0,x.shape[1]-2))
        v=c@cov@c
        print(label,v,t.ppf(.975,6-rank)*np.sqrt(v))
        print([(pairs[i][0],int(np.linalg.matrix_rank(z)),bool(np.linalg.norm(c-c@np.linalg.pinv(z)@z)<1e-8)) for i in range(6) for z in [np.delete(x,i,0)]])
```

Interpretation: continuous adjustment has lower nominal variance cost under the chosen design, but its linear orientation-effect assumption is unverified. Do not choose it as primary or claim orientation correction by model precision. Run-specific orientation is a sequencing diagnostic, not a certified technical covariate, and RF remains the expected kit orientation. No new QL fit, no change to existing thresholds/fixed82/selected21, no retry of blocked source comparisons, no new orthology claim. Uniform unstranded exploratory results and strict numerical replay HOLD unchanged. Scientific HOLD, draft only.
