"""Decompose regional precision and inspect conditional contrast stability.
Uses previous fixed 1099-variant result only; no new tests or threshold changes."""
import pathlib,sys,json,hashlib,math,statistics,collections
p=pathlib.Path(sys.argv[1]);o=pathlib.Path(sys.argv[2])
def sha(b):return hashlib.sha256(b).hexdigest()
raw=(p/'regional_las_power_missing_lead.json').read_bytes();assert sha(raw)=='1c24ea815c8b38aa3e8471dd1809e0fce3c2bf2ed6487bb3b73247b65b26b55d'
d=json.loads(raw);rows=d['rows'];assert len(rows)==1099 and all(x['frozen'] for x in rows)
# SE-derived information proportional to genotype variance times other design factors only under idealized approximation.
# Residual ratio not a sample size estimate, just algebraic diagnostic.
groups={'all':rows,'frequency_ratio_0.8_to_1.25':[r for r in rows if .8<=r['allele_variance_ratio_EAS_EUR']<=1.25],'EAS_higher_allele_variance':[r for r in rows if r['allele_variance_ratio_EAS_EUR']>1],'EAS_lower_or_equal_allele_variance':[r for r in rows if r['allele_variance_ratio_EAS_EUR']<=1]}
def med(a):return statistics.median(a) if a else None
summary={}
for k,a in groups.items():
 summary[k]={'n':len(a),'EAS_SE_greater':sum(r['SE_EAS']>r['SE_EUR'] for r in a),'median_information_ratio':med([r['information_ratio_EAS_EUR'] for r in a]),'median_allele_variance_ratio':med([r['allele_variance_ratio_EAS_EUR'] for r in a]),'median_information_over_allele_variance_ratio':med([r['information_ratio_EAS_EUR']/r['allele_variance_ratio_EAS_EUR'] for r in a]),'median_EAS_SE':med([r['SE_EAS'] for r in a]),'median_EUR_SE':med([r['SE_EUR'] for r in a])}
# Count stability across three prespecified rho scenarios, not new discoveries.
patterns=collections.Counter(''.join('1' if r['contrast'][str(rho)]['p_conditional']<.05 else '0' for rho in [-.5,0,.5]) for r in rows)
assert sum(patterns.values())==1099
# If genuinely equal fixed beta, power difference can produce one-sided detection; conditional independence illustrative only.
power_summary={}
for b in [.05,.1,.2]:
 a=[r['power_fixed_beta'][str(b)] for r in rows]
 power_summary[str(b)]={'mean_EAS_only_detection_assuming_independence':statistics.mean(v['EAS']*(1-v['EUR']) for v in a),'mean_EUR_only_detection_assuming_independence':statistics.mean(v['EUR']*(1-v['EAS']) for v in a),'mean_both_detection_assuming_independence':statistics.mean(v['EAS']*v['EUR'] for v in a),'mean_neither_detection_assuming_independence':statistics.mean((1-v['EAS'])*(1-v['EUR']) for v in a)}
 assert abs(sum(power_summary[str(b)].values())-1)<1e-12
out={'parent_sha256':sha(raw),'strata':summary,'contrast_nominal_pattern_rho_minus_half_zero_plus_half':dict(patterns),'conditional_detection_asymmetry':power_summary,'limitations':['Frequency ratio 0.8–1.25 is a descriptive stratification, not a scientific gate. Information divided by allele variance is not effective N; imputation, design, phenotype, LD and ascertainment may contribute.','Power estimates assume fixed true beta and normal approximation; joint detection assumes independent estimation only for illustration, not authenticated sample independence.','LD-dependent regional variants; percentages are descriptive averages, not independent replication probabilities.']}
b=json.dumps(out,sort_keys=True,indent=2,allow_nan=False).encode();o.write_bytes(b);assert o.read_bytes()==b
print(json.dumps(out));print('SHA256',sha(b))
