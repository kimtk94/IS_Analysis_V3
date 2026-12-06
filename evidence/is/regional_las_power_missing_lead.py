"""Offline fixed-window LAS power and missing lead diagnostics.
Input: existing verified aggregate TSVs only. No new association or replication.
"""
import pathlib,sys,hashlib,csv,json,math,statistics,collections
p=pathlib.Path(sys.argv[1]);outpath=pathlib.Path(sys.argv[2])
def sha(b):return hashlib.sha256(b).hexdigest()
def load(n,h):
 b=(p/n).read_bytes();assert sha(b)==h
 return list(csv.DictReader(b.decode('utf-8-sig').splitlines(),delimiter='\t'))
spec={'EAS':('15927270787_regional_source.tsv','eca7cd381af54883043dd2d7368fe09761240b1afdbe38267195897b1d2ad545',1924),'EUR':('15927135726_regional_source.tsv','dc61b3978a87634e5438e516834e277d20986f624fa833f4e96351690701a127',1992)}
q=load('15921149285_target_chr10.tsv','5436efcaf1cdf8145b94291eb62e7ffcda483a2070de4366de300a0e04f37119')
lo,hi=35333363,36333363
def key(x):return (x['rsid'],int(x['base_pair_location']),''.join(sorted([x['effect_allele'],x['other_allele']])))
def cdf(x):return .5*math.erfc(-x/math.sqrt(2))
def power(b,se,z=1.959963984540054):
 u=abs(b)/se;return cdf(u-z)+cdf(-u-z)
def pval(z):return math.erfc(abs(z)/math.sqrt(2))
assert abs(power(0,1)-.05)<1e-10 and power(.2,.02)>.999
g={};rawg={}
for pop,(n,h,c) in spec.items():
 rows=load(n,h);assert len(rows)==c
 rawg[pop]=rows
 a=[x for x in rows if x['hm_code'] in {'10','11','12','13'} and x['rsid'].startswith('rs') and x['rsid'][2:].isdigit() and x['effect_allele'] in ['A','C','G','T'] and x['other_allele'] in ['A','C','G','T'] and x['effect_allele']!=x['other_allele'] and lo<=int(x['base_pair_location'])<=hi]
 assert len({key(x) for x in a})==len(a)
 g[pop]={key(x):x for x in a}
common=set(g['EAS'])&set(g['EUR'])
rows=[]
for k in sorted(common):
 e,u=[g[pop][k] for pop in ['EAS','EUR']]
 assert e['in_frozen_intersection']==u['in_frozen_intersection']
 # Canonical lexicographic allele, not REF/ALT inference.
 ea=k[2][0]
 def align(x):
  b,se,f=map(float,[x['beta'],x['standard_error'],x['effect_allele_frequency']])
  assert math.isfinite(b) and se>0 and 0<f<1
  if x['effect_allele']!=ea:b,f=-b,1-f
  return b,se,f
 be,see,fe=align(e);bu,seu,fu=align(u)
 # Fixed effect magnitudes, not noisy observed effects as truth.
 r={'key':k,'canonical_effect_allele':ea,'frozen':e['in_frozen_intersection']=='1','palindromic':k[2] in ['AT','CG'],'beta_EAS':be,'beta_EUR':bu,'SE_EAS':see,'SE_EUR':seu,'EAF_EAS':fe,'EAF_EUR':fu,'SE_ratio_EAS_EUR':see/seu,'information_ratio_EAS_EUR':(seu/see)**2,'allele_variance_ratio_EAS_EUR':fe*(1-fe)/(fu*(1-fu)),'power_fixed_beta':{str(b):{'EAS':power(b,see),'EUR':power(b,seu)} for b in [.05,.10,.20]},'contrast':{}}
 for rho in [-.5,0,.5]:
  s=math.sqrt(see**2+seu**2-2*rho*see*seu);r['contrast'][str(rho)]={'delta':be-bu,'se':s,'p_conditional':pval((be-bu)/s)}
 rows.append(r)
assert len(rows)>0
def summ(a):
 def quant(v):
  v=sorted(v);return {'min':v[0],'q25':statistics.quantiles(v,n=4,method='inclusive')[0],'median':statistics.median(v),'q75':statistics.quantiles(v,n=4,method='inclusive')[2],'max':v[-1]}
 return {'n':len(a),'SE_ratio':quant([r['SE_ratio_EAS_EUR'] for r in a]),'information_ratio':quant([r['information_ratio_EAS_EUR'] for r in a]),'allele_variance_ratio':quant([r['allele_variance_ratio_EAS_EUR'] for r in a]),'EAS_SE_greater':sum(r['SE_EAS']>r['SE_EUR'] for r in a),'power':{str(b):{pop:{'median':statistics.median(r['power_fixed_beta'][str(b)][pop] for r in a),'at_least_80pct':sum(r['power_fixed_beta'][str(b)][pop]>=.8 for r in a)} for pop in ['EAS','EUR']} for b in [.05,.10,.20]},'conditional_contrast_nominal_counts':{str(rho):sum(r['contrast'][str(rho)]['p_conditional']<.05 for r in a) for rho in [-.5,0,.5]}}
lead='rs875656';pos=35740255
lead_info={'GWAS':{},'Haglund':{},'reference':{}}
for pop,rr in rawg.items():
 found=[x for x in rr if x['rsid']==lead or int(x['base_pair_location'])==pos]
 lead_info['GWAS'][pop]=[{k:x[k] for k in ['rsid','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','hm_code','in_frozen_intersection']} for x in found]
for gene in ['CCNY','CCNY-AS1','FZD8']:
 a=[x for x in q if x['gene']==gene]; found=[x for x in a if x['SNP']==lead or int(x['position'])==pos]
 near=sorted(a,key=lambda x:abs(int(x['position'])-pos))[:2]
 lead_info['Haglund'][gene]={'exact_rsid_or_position':len(found),'nearest_rows':[{'rsid':x['SNP'],'position':int(x['position']),'distance_bp':abs(int(x['position'])-pos),'p':float(x['p.value'])} for x in near]}
refpath=p.parent/'is_reference_evidence_20261206'/'reference_annotation_ld_adjudication.json'
b=refpath.read_bytes();assert sha(b)=='f157671f159411b6d675930849df8da2f39e8a7e568bd33f43335421f06d7093'
ref=json.loads(b);lead_info['reference']=ref['anchors'][lead]
out={'scope':'fixed regional power and missing-signal diagnostic, not independent replication','window':[lo,hi],'source_runs':[47506145112,47493720850,47631286570],'source_hashes':spec,'summary':{'all_common':summ(rows),'frozen_common':summ([r for r in rows if r['frozen']]),'nonpalindromic_frozen':summ([r for r in rows if r['frozen'] and not r['palindromic']])},'rs875656':lead_info,'rows':rows,'limitations':['Two-sided normal approximate power at illustrative fixed log-OR magnitudes 0.05,0.10,0.20 and nominal alpha 0.05; not actual cohort power or a changed study threshold.','SE-based information ratio is not sample size ratio; allele variance ratio is descriptive only. No LD adjustment or causal effect inference.','Contrasts conditional on assumed correlations, not estimated overlap; dependent regional tests, nominal counts are not validated discoveries.','rs875656 missing from extracted eQTL rows does not establish why it was untested or absent. Reference monomorphism is panel-specific, not cohort evidence.']}
raw=json.dumps(out,sort_keys=True,indent=2,allow_nan=False).encode();outpath.write_bytes(raw);assert outpath.read_bytes()==raw
print(json.dumps({k:out[k] for k in ['summary','rs875656']}));print('SHA256',sha(raw))
