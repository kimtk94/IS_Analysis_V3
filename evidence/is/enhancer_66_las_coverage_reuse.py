"""Re-adjudicate prior #1065 failed acquisition using existing verified LAS regional TSVs.
No retry of unavailable endpoint. No new association, no formal coloc.
"""
import pathlib,sys,csv,json,hashlib,collections,math
p=pathlib.Path(sys.argv[1]);o=pathlib.Path(sys.argv[2])
sha=lambda b:hashlib.sha256(b).hexdigest()
def read(f,h):
 b=f.read_bytes();assert sha(b)==h,f.name;return b
ref=json.loads(read(p.parent/'is_reference_evidence_20261206'/'reference_annotation_ld_adjudication.json','f157671f159411b6d675930849df8da2f39e8a7e568bd33f43335421f06d7093'))
assert len(ref['rows'])==66
spec={'EAS':('15927270787_regional_source.tsv','eca7cd381af54883043dd2d7368fe09761240b1afdbe38267195897b1d2ad545',1924),'EUR':('15927135726_regional_source.tsv','dc61b3978a87634e5438e516834e277d20986f624fa833f4e96351690701a127',1992)}
gw={};source={}
for pop,(n,h,num) in spec.items():
 rr=list(csv.DictReader(read(p/n,h).decode('utf-8-sig').splitlines(),delimiter='\t'));assert len(rr)==num
 idx=collections.defaultdict(list)
 for r in rr:
  if r['chromosome'] in ['10','chr10']:
   idx[int(r['base_pair_location'])].append(r)
 assert min(idx)<=min(r['position'] for r in ref['rows']) and max(idx)>=max(r['position'] for r in ref['rows'])
 gw[pop]=idx;source[pop]={'rows':num,'min_position':min(idx),'max_position':max(idx),'artifact':int(n.split('_')[0]),'sha256':h}
out=[]
for r in ref['rows']:
 pos=r['position'];refpair=sorted([r['REF'],r['ALT']]);assert len(refpair)==2 and len(set(refpair))==2
 for pop,idx in gw.items():
  pp=r['populations'][pop];hits=idx.get(pos,[]);exact=[x for x in hits if sorted([x['effect_allele'],x['other_allele']])==refpair]
  z={'region':r['region'],'position':pos,'REF':r['REF'],'ALT':r['ALT'],'reference_rsids':r['rsids'],'reference_polymorphic':pp['polymorphic'],'reference_ALT_AF':pp['ALT_AF'],'population':pop,'position_rows':len(hits),'pair_rows':len(exact),'status':None}
  if not hits:z['status']='NO_POSITION_IN_EXTRACT'
  elif not exact:z['status']='POSITION_ALLELE_MISMATCH'
  elif len(exact)!=1:z['status']='DUPLICATE_PAIR'
  else:
   x=exact[0]
   z['source_rsid']=x['rsid'];z['hm_code']=x['hm_code']
   if x['hm_code'] not in ['10','11','12','13']:z['status']='NON_STRICT_HARMONIZATION'
   elif r['rsids'] and x['rsid'] not in r['rsids']:z['status']='ANNOTATION_ID_MISMATCH'
   else:
    try:
     b,se,f,pv=map(float,[x['beta'],x['standard_error'],x['effect_allele_frequency'],x['p_value']])
     assert all(map(math.isfinite,[b,se,f,pv])) and se>0 and 0<=f<=1 and 0<pv<=1
     if x['effect_allele']!=r['ALT']:b,f=-b,1-f
     z.update(status='EXACT_PAIR_ID' if r['rsids'] else 'EXACT_PAIR_ID_UNVERIFIED',beta_ALT=b,SE=se,ALT_AF=f,p=pv,frozen=x['in_frozen_intersection']=='1',abs_AF_difference=abs(f-pp['ALT_AF']))
    except (ValueError,TypeError,AssertionError):z['status']='NUMERIC_HOLD'
  out.append(z)
assert len(out)==132 and sum(x['reference_polymorphic'] for x in out)==18
def summ(a):
 ok=[x for x in a if x['status'] in ['EXACT_PAIR_ID','EXACT_PAIR_ID_UNVERIFIED']]
 return {'n':len(a),'status':dict(collections.Counter(x['status'] for x in a)),'matched':len(ok),'identity_verified':sum(x['status']=='EXACT_PAIR_ID' for x in ok),'nominal_p_lt_005_descriptive':sum(x['p']<.05 for x in ok),'frozen':sum(x['frozen'] for x in ok),'min_p':min((x['p'] for x in ok),default=None)}
summary={'all':summ(out),'polymorphic':summ([x for x in out if x['reference_polymorphic']]),'monomorphic':summ([x for x in out if not x['reference_polymorphic']]),'population':{pop:summ([x for x in out if x['population']==pop]) for pop in gw},'region_population':{reg:{pop:summ([x for x in out if x['region']==reg and x['population']==pop]) for pop in gw} for reg in ref['regions']}}
result={'scope':'offline adjudication of fixed 66 reference SNVs against existing same-discovery LAS regional extracts; replaces failed acquisition with evidence, not independent replication','source':source,'reference_result_sha256':'f157671f159411b6d675930849df8da2f39e8a7e568bd33f43335421f06d7093','summary':summary,'rows':out,'limits':['Coverage only within existing regional extract; no-position does not establish untested or no association.','Reference polymorphism does not imply polymorphism in GWAS cohort. Exact pair without annotation rsID is a separate provisional tier.','Existing GWAS source is same discovery, not replication. No new association testing or inference of shared mechanism.']}
b=json.dumps(result,sort_keys=True,indent=2,allow_nan=False).encode();o.write_bytes(b);assert o.read_bytes()==b
print(json.dumps(summary));print('MATCHES',json.dumps([x for x in out if x['status'].startswith('EXACT_PAIR')]));print('SHA256',sha(b))
