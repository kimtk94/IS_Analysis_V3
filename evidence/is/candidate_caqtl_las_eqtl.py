"""Candidate-level cross-source comparison; not independent replication.
Inputs: pinned aggregate reports from prior LAS and endothelial eQTL artifacts,
and coronary caQTL linkage output. No external source access.
Usage: python candidate_caqtl_las_eqtl.py INPUT_DIR OUTPUT_JSON
"""
import csv, json, math, pathlib, hashlib, sys, unittest
P=pathlib.Path(sys.argv[1]); OUT=pathlib.Path(sys.argv[2])
def sha(b):return hashlib.sha256(b).hexdigest()
def read(name,h):
 b=(P/name).read_bytes();assert sha(b)==h, name
 return b
def tsv(name,h):return list(csv.DictReader(read(name,h).decode('utf-8-sig').splitlines(),delimiter='\t'))
def pval(z):return math.erfc(abs(z)/math.sqrt(2))
def align(ea,oa,ref,alt,b):
 if (ea,oa)==(alt,ref):return b
 if (ea,oa)==(ref,alt):return -b
 raise ValueError('allele mismatch')
def ci(b,se):return [b-1.959963984540054*se,b+1.959963984540054*se]
def compare(a,b,rho):
 v=a['se']**2+b['se']**2-2*rho*a['se']*b['se'];assert v>0
 d=a['beta_ALT']-b['beta_ALT'];s=math.sqrt(v)
 return {'rho_assumed':rho,'delta_beta_EAS_minus_EUR':d,'se_delta':s,'ci95':ci(d,s),'p_two_sided_conditional':pval(d/s)}
# Deterministic unit-level safety checks.
assert align('A','G','G','A',0.2)==0.2
assert align('G','A','G','A',0.2)==-0.2
try:align('T','C','G','A',0.2);raise AssertionError('mismatch accepted')
except ValueError:pass
assert abs(pval(0)-1)<1e-15
assert compare({'beta_ALT':1,'se':1},{'beta_ALT':1,'se':1},0)['p_two_sided_conditional']==1
spec={'EAS':('15927270787_regional_source.tsv','eca7cd381af54883043dd2d7368fe09761240b1afdbe38267195897b1d2ad545',1924),'EUR':('15927135726_regional_source.tsv','dc61b3978a87634e5438e516834e277d20986f624fa833f4e96351690701a127',1992)}
eqname='15921149285_target_chr10.tsv';eqhash='5436efcaf1cdf8145b94291eb62e7ffcda483a2070de4366de300a0e04f37119'
caqname='coronary_caqtl_linkage_gate.json';caqhash='e7484a1938c023abc2b6f13c8cadcc52cf2f10d751a55117f0425c899e90f95f'
caq=json.loads(read(caqname,caqhash)); assert len(caq['hits'])==2
las={k:tsv(n,h) for k,(n,h,_) in spec.items()};assert all(len(las[k])==v[2] for k,v in spec.items())
qtl=tsv(eqname,eqhash);assert len(qtl)==7445
audit=json.loads(read('15921149285_audit.json','1a25d14215cd890b12776c223d27d3df19a0ebca9f972894aba6c5c8b93b3bfb'))
assert audit['md5_verified'] and audit['target_rows']=={'FZD8':3591,'CCNY':3854,'CCNY-AS1':0}
prov=json.loads(read('15933010474_ci_public_gwas_evidence.json','9a485bfe50a4b5a8505ae207951a3ddd466ecb47ffca4535f1ef5ebff1246e2c'))
assert prov['independent_replication']=='NOT_ESTABLISHED'
out={'scope':'two fixed caQTL candidates from previous public screen; GIGASTROKE same discovery; Haglund endothelial expression is different molecular phenotype, not caQTL replication','sources':{'LAS':spec,'Haglund':[eqname,eqhash],'coronary_caqtl':[caqname,caqhash]},'rows':[]}
for h in caq['hits']:
 rs,pos,ref,alt=h['rsid'],h['position'],h['ref'],h['alt'];assert (ref,alt)==('G','A')
 r={'rsid':rs,'position_literal':pos,'ref':ref,'alt':alt,'caqtl_group':h['group'],'caqtl_p':h['published_p'],'caqtl_Q':h['published_Q'],'LAS':{},'endothelial_eQTL':{}}
 for pop,rows in las.items():
  a=[x for x in rows if x['rsid']==rs or int(x['base_pair_location'])==pos];assert len(a)==1
  x=a[0];assert (x['rsid'],x['chromosome'],int(x['base_pair_location']))==(rs,'10',pos)
  assert x['hm_code'] in {'10','11','12','13'} and x['in_frozen_intersection']=='1'
  b=float(x['beta']);se=float(x['standard_error']);af=float(x['effect_allele_frequency']);p=float(x['p_value'])
  assert math.isfinite(b) and se>0 and 0<=af<=1 and 0<p<=1
  beta=align(x['effect_allele'],x['other_allele'],ref,alt,b);af_alt=af if x['effect_allele']==alt else 1-af
  rec={'beta_ALT':beta,'se':se,'ALT_AF':af_alt,'p_published':p,'p_normal_approx':pval(beta/se),'ci95_beta':ci(beta,se),'OR_ALT':math.exp(beta),'ci95_OR':[math.exp(v) for v in ci(beta,se)],'hm_code':x['hm_code'],'in_frozen_intersection':True,'source_effect_allele':x['effect_allele']}
  r['LAS'][pop]=rec
 # Sample overlap unverified: conditional sensitivity, not inferential confirmation.
 a,b=r['LAS']['EAS'],r['LAS']['EUR'];r['effect_contrast']=[compare(a,b,rho) for rho in [-.5,0,.5]]
 r['abs_ALT_AF_difference']=abs(a['ALT_AF']-b['ALT_AF'])
 # MAF parity is descriptive only; different populations and assay cohorts.
 r['LAS_vs_published_reference_MAF']={k:{'LAS_minor_AF':min(v['ALT_AF'],1-v['ALT_AF']),'caQTL_table_reference_MAF':h['frequency'][k.lower()+'_MAF'],'difference':min(v['ALT_AF'],1-v['ALT_AF'])-h['frequency'][k.lower()+'_MAF']} for k,v in r['LAS'].items()}
 for gene in ['CCNY','CCNY-AS1','FZD8']:
  a=[x for x in qtl if x['gene']==gene and (x['SNP']==rs or int(x['position'])==pos)]
  if not a:r['endothelial_eQTL'][gene]={'status':'NO_EXTRACTED_ROW'};continue
  assert len(a)==1;x=a[0];assert (x['SNP'],x['chrom'],int(x['position']))==(rs,'chr10',pos)
  b=float(x['beta']);t=float(x['t.stat']);se=float(x['SE_reconstructed']);assert x['SE_status']=='conditional_same_model' and se>0 and abs(b/t-se)<1e-10
  beta=align(x['effect_allele'],x['other_allele'],ref,alt,b)
  r['endothelial_eQTL'][gene]={'status':'DESCRIPTIVE_CONDITIONAL_SE','beta_ALT':beta,'se_conditional':se,'source_effect_allele':x['effect_allele'],'p_published':float(x['p.value']),'FDR_published':float(x['FDR']),'approx_normal_ci95':ci(beta,se),'source_MAF':float(x['maf'])}
 out['rows'].append(r)
out['summary']={'candidate_count':len(out['rows']),'LAS_exact_strict_matches':sum(len(r['LAS']) for r in out['rows']),'LAS_nominal_p_lt_005':sum(x['p_published']<.05 for r in out['rows'] for x in r['LAS'].values()),'eQTL_exact_rows':sum(x['status']=='DESCRIPTIVE_CONDITIONAL_SE' for r in out['rows'] for x in r['endothelial_eQTL'].values()),'eQTL_no_extracted_rows':sum(x['status']=='NO_EXTRACTED_ROW' for r in out['rows'] for x in r['endothelial_eQTL'].values()),'eQTL_FDR_lt_005':sum(x.get('FDR_published',1)<.05 for r in out['rows'] for x in r['endothelial_eQTL'].values()),'conditional_contrast_p_lt_005':sum(x['p_two_sided_conditional']<.05 for r in out['rows'] for x in r['effect_contrast']),'contrast_scenarios':6,'independent_LAS_replication':False,'formal_coloc':False}
out['limitations']=['Same discovery release, not replication. Exact rsID, coordinate and allele match is a literal cross-source identity check; independent genome-build authentication still required.','No ancestry contrast independence assumption confirmed; rho values are illustrative conditional sensitivity only, not estimated covariance.','Published p/FDR preserved. Nominal p<0.05 counts are descriptive, not a new threshold or evidence of replication.','Conditional eQTL SE uses source beta/t; normal CIs illustrative. No MR, causality or independent caQTL replication.','CCNY-AS1 absent from extracted source target rows; not proof of no expression or association.']
raw=json.dumps(out,indent=2,sort_keys=True,allow_nan=False).encode();OUT.write_bytes(raw);assert OUT.read_bytes()==raw
print(json.dumps(out));print('SHA256',sha(raw))
