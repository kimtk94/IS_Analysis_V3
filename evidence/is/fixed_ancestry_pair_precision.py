"""Fixed ancestry-pair precision and detection diagnostic.
Uses previously frozen profile and source archive. Not new association testing.
"""
import pathlib,sys,json,zipfile,hashlib,math,statistics,collections
p=pathlib.Path(sys.argv[1]);o=pathlib.Path(sys.argv[2])
def sha(b):return hashlib.sha256(b).hexdigest()
b=(p/'profiles.json').read_bytes();assert sha(b)=='6ae4ce515c315228b7148c52fb600882b405168baf0bb4e85fd0a35c64f207ea'
a=json.loads(b);assert len(a)==96 and len({(x['region'],x['phenotype']) for x in a})==96
z=(p/'source.zip').read_bytes();assert sha(z)=='41fc1002cf10b3ac7ab94c7af945822b73dbdd4072b04e549a28eba156f09690'
with zipfile.ZipFile(p/'source.zip') as zz:
 assert zz.testzip() is None
 raw=zz.read('contrasts.json');assert sha(raw)=='99c207a2e229e415edc4d830bb1fe094eabc9dbc413046bd04df5afebfaf11d8';source=json.loads(raw)
assert source['family']==192 and source['matched_contrasts']==158 and source['matched_cells']==170
def cdf(x):return .5*math.erfc(-x/math.sqrt(2))
def power(beta,se):u=abs(beta)/se;return cdf(u-1.959963984540054)+cdf(-u-1.959963984540054)
assert abs(power(0,1)-.05)<1e-10
def cls(x):
 e,u=x['EAS_p']<.05,x['EUR_p']<.05
 if e and u:return 'both_nominal_same' if x['EAS_beta_alt']*x['EUR_beta_alt']>0 else 'both_nominal_opposite'
 return 'EAS_only_nominal' if e else 'EUR_only_nominal' if u else 'neither_nominal'
rows=[];holds=[]
for x in a:
 if x['class']=='HOLD':holds.append({'region':x['region'],'phenotype':x['phenotype'],'rsid':x['rsid']});continue
 assert cls(x)==x['class'];e,u=x['EAS_se'],x['EUR_se'];assert e>0 and u>0
 f,h=x['EAS_alt_eaf'],x['EUR_alt_eaf'];assert 0<f<1 and 0<h<1
 r={k:x[k] for k in ['region','phenotype','rsid','class','EAS_beta_alt','EUR_beta_alt','EAS_se','EUR_se','EAS_p','EUR_p','EAS_alt_eaf','EUR_alt_eaf','maxvar_adj']}
 r.update({'SE_ratio':e/u,'information_ratio':(u/e)**2,'allele_variance_ratio':f*(1-f)/(h*(1-h)),'EAS_more_precise':e<u,'one_sided_detection_in_more_precise_population': (e<u if x['class']=='EAS_only_nominal' else u<e if x['class']=='EUR_only_nominal' else None),'fixed_effect_power':{str(v):{'EAS':power(v,e),'EUR':power(v,u)} for v in [.05,.10,.20]}})
 rows.append(r)
assert len(rows)==74 and len(holds)==22
def summarize(v):
 cnt=collections.Counter(x['class'] for x in v);one=[x for x in v if x['one_sided_detection_in_more_precise_population'] is not None]
 med=lambda q:statistics.median(q) if q else None
 out={'paired':len(v),'observed_classes':dict(cnt),'EAS_more_precise':sum(x['EAS_more_precise'] for x in v),'median_SE_ratio':med([x['SE_ratio'] for x in v]),'median_information_ratio':med([x['information_ratio'] for x in v]),'median_allele_variance_ratio':med([x['allele_variance_ratio'] for x in v]),'one_population_nominal_n':len(one),'nominal_in_more_precise_population_n':sum(x['one_sided_detection_in_more_precise_population'] for x in one),'maxvar_bonferroni_192_lt_005':sum(x['maxvar_adj']<.05 for x in v),'scenarios':{}}
 for b in [.05,.10,.20]:
  probs=[x['fixed_effect_power'][str(b)] for x in v]
  out['scenarios'][str(b)]={'median_EAS_power':med([q['EAS'] for q in probs]),'median_EUR_power':med([q['EUR'] for q in probs]),'expected_EAS_only_under_independence':math.fsum(q['EAS']*(1-q['EUR']) for q in probs),'expected_EUR_only_under_independence':math.fsum(q['EUR']*(1-q['EAS']) for q in probs),'expected_both_under_independence':math.fsum(q['EAS']*q['EUR'] for q in probs),'expected_neither_under_independence':math.fsum((1-q['EAS'])*(1-q['EUR']) for q in probs)}
  assert abs(sum(out['scenarios'][str(b)][k] for k in ['expected_EAS_only_under_independence','expected_EUR_only_under_independence','expected_both_under_independence','expected_neither_under_independence'])-len(v))<1e-9
 return out
groups={'all':rows,**{k:[x for x in rows if x['phenotype']==k] for k in ['AIS','LAS','CES','SVS']}}
out={'scope':'96 frozen ancestry pairs of 192 total contrasts; 74 paired and 22 HOLD; subtype within-ancestry contrasts not included','source_archive_sha256':sha(z),'source_json_sha256':sha(raw),'profile_sha256':sha(b),'fixed_family':192,'matched_contrasts':158,'unmatched_contrasts':34,'summary':{k:summarize(v) for k,v in groups.items()},'class_precision':{k:{'n':len(v),'median_SE_ratio':statistics.median(x['SE_ratio'] for x in v),'EAS_more_precise':sum(x['EAS_more_precise'] for x in v)} for k in sorted({x['class'] for x in rows}) if (v:=[x for x in rows if x['class']==k])},'hold_rows':holds,'rows':rows,'limits':['Profiles are existing derived data, not independently re-extracted from source associations. Archive digest and fixed family counts checked.','Nominal significance is descriptive and dependent on discovery selection. Fixed 192-family adjusted max-variance results retained, not reclassified.','Equal true beta scenarios and independence illustrative, not a fit or null calibration; expected counts not a test of observed deviations.','No LD adjustment, independent cohort replication or formal coloc.']}
rawout=json.dumps(out,sort_keys=True,indent=2,allow_nan=False).encode();o.write_bytes(rawout);assert o.read_bytes()==rawout
print(json.dumps({k:out[k] for k in ['summary','class_precision']}));print('SHA256',sha(rawout))
