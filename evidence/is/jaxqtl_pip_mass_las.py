"""Offline PIP-mass and LAS signal diagnostic, reusing prior chain-verified mappings.
No new liftover, no probability of colocalization, no new association.
"""
import pathlib,sys,csv,gzip,json,hashlib,zipfile,collections,math,statistics
p=pathlib.Path(sys.argv[1]);o=pathlib.Path(sys.argv[2]);root=p.parent
a=root/'is_jaxqtl_20261205_author_artifact';g=root/'is_caqtl_gwas_join_20261206'
def sha(b):return hashlib.sha256(b).hexdigest()
def read(f,h):b=f.read_bytes();assert sha(b)==h,f.name;return b
def tsv(b):return list(csv.DictReader(b.decode('utf-8-sig').splitlines(),delimiter='\t'))
mp=tsv(read(a/'expanded_cs_comparison'/'mapping.tsv','730fefd4eec220445dc79eed1d0fbb1c04e6315f3961270688c77b13d8b61682'));assert len(mp)==19917
prior=tsv(gzip.decompress(read(root/'is_jaxqtl_20261205_bmem'/'joined_rows.tsv.gz','2918fb24520fbab8409b46247491612861842836643ddbf586971f1c72bf5693')))
exact={x['snp']:x for x in prior if x['gene']=='CCNY-AS1'};assert len(exact)==357
ld=json.loads(read(p/'15516103652_pairs.json','eff38d47b1b863d3f499fca9013935a1a89a848617a4ad1282957dff7f5a5b12'))
cs={x['gwas_rsid'] for x in ld};assert len(cs)==18
gw={}
for pop,n,h in [('EAS','15927270787_regional_source.tsv','eca7cd381af54883043dd2d7368fe09761240b1afdbe38267195897b1d2ad545'),('EUR','15927135726_regional_source.tsv','dc61b3978a87634e5438e516834e277d20986f624fa833f4e96351690701a127')]:
 rows=tsv(read(g/n,h));d=collections.defaultdict(list)
 for x in rows:
  if x['hm_code'] in ['10','11','12','13'] and x['rsid'].startswith('rs') and len(x['effect_allele'])==len(x['other_allele'])==1 and x['effect_allele']!=x['other_allele']:d[x['rsid']].append(x)
 gw[pop]=d
report=json.loads(read(p/'15862378565_report.json','db1ba66e186743f003f4b06c8b20317b1dbbeb737d9093cf36f7e2a76a594e3c'))
mapping={}
for x in mp:
 k=(x['cell'],x['pop'],x['snp']);assert k not in mapping;mapping[k]=x
out={'scope':'PIP mass diagnostics from existing chain-verified reference mappings; no new liftover or coloc','frozen_LAS_CS_rsids':sorted(cs),'results':[]}
for t in report['targets']:
 cell=t['name'].split('.')[1];rows=tsv(gzip.decompress(read(p/('15862378565_'+t['name']),t['sha256'])));assert len(rows)==1409
 total=math.fsum(float(x['pip']) for x in rows);assert total>0
 for pop in ['EAS','EUR']:
  detail=[]
  for x in rows:
   snp=x['snp'];_,pos,ref,alt,build=snp.split('_');assert build=='b37';pi=float(x['pip']);assert 0<=pi<=1
   m=mapping.get((cell,pop,snp));e=exact.get(snp);rs=m['rsid'] if m else None
   if m:assert abs(float(m['pip'])-pi)<1e-12 and m['cs1']==x['cs1']
   if e and m:assert e['rsid']==rs
   # exact 357 prior has both coordinates; expanded reference mapping is a separate tier.
   y=None
   if rs and len(gw[pop].get(rs,[]))==1:
    z=gw[pop][rs][0]
    if sorted([ref,alt])==sorted([z['effect_allele'],z['other_allele']]) and (not e or int(e['GRCh38_pos'])==int(z['base_pair_location'])):y=z
   detail.append({'snp':snp,'pip':pi,'cs1':x['cs1']=='1','prior_reference_rsid':rs,'prior_exact_357':bool(e),'strict_gwas_match':bool(y),'frozen_CS':bool(y and rs in cs),'gwas_p':float(y['p_value']) if y else None,'gwas_z2':(float(y['beta'])/float(y['standard_error']))**2 if y else None})
  mapped=[x for x in detail if x['prior_reference_rsid']];matched=[x for x in detail if x['strict_gwas_match']];strict=[x for x in matched if x['prior_exact_357']]
  def mass(v):return math.fsum(x['pip'] for x in v)
  mm=mass(matched);assert mm>0
  cms=mass([x for x in matched if x['frozen_CS']]);missing=max(0,total-mm)
  lead=max(detail,key=lambda x:x['pip'])
  out['results'].append({'cell':cell,'population':pop,'rows':len(rows),'total_marginal_PIP':total,'mapped_rows':len(mapped),'mapped_PIP_fraction':mass(mapped)/total,'strict_GWAS_rows':len(matched),'strict_GWAS_PIP_fraction':mm/total,'prior_357_GWAS_rows':len(strict),'prior_357_PIP_fraction':mass(strict)/total,'observed_CS_PIP_fraction':cms/total,'worst_case_missing_CS_PIP_fraction_upper':min(1,(cms+missing)/total),'weighted_mean_GWAS_z2_matched':math.fsum(x['pip']*x['gwas_z2'] for x in matched)/mm,'unweighted_mean_GWAS_z2_matched':statistics.mean(x['gwas_z2'] for x in matched),'cs1_PIP_fraction':mass([x for x in detail if x['cs1']])/total,'lead':lead,'details':detail})
out['limitations']=['Marginal PIP fractions normalized by total PIP, not posterior probability of shared causal variant; multi-effect models can sum above one.','Expanded mapping provenance is reused, not independently re-run; strict GWAS match requires rsID and unordered allele pair, with GRCh38 position additionally verified where prior 357 mapping exists.','Worst-case upper bound allocates all unmatched PIP mass to frozen CS, deliberately conservative, not an estimated probability.','GWAS Z2 weighted means are descriptive on LD-correlated variants, not significance tests. Same discovery LAS and shared cell donors. No formal coloc or independent replication.']
b=json.dumps(out,sort_keys=True,indent=2,allow_nan=False).encode();o.write_bytes(b);assert o.read_bytes()==b
for r in out['results']:print(json.dumps({k:v for k,v in r.items() if k!='details'}))
print('SHA256',sha(b))
