"""Cross-tissue selected molecular evidence integration, offline.
Input: verified extracted GitHub artifacts and existing LAS/Haglund TSVs.
No allele orientation inferred from AIDA, no cross-build join for jaxQTL.
"""
import pathlib,sys,json,csv,gzip,hashlib,math,statistics,collections
p=pathlib.Path(sys.argv[1]);g=p.parent/'is_caqtl_gwas_join_20261206';outpath=pathlib.Path(sys.argv[2])
def sha(b):return hashlib.sha256(b).hexdigest()
def read(base,n,h):
 b=(base/n).read_bytes();assert sha(b)==h,n;return b
def J(n,h):return json.loads(read(p,n,h))
def T(n,h):return list(csv.DictReader(read(g,n,h).decode('utf-8-sig').splitlines(),delimiter='\t'))
a=J('15518040205_selected_rows.json','a30b95dacae9025aae8dc4f4c4328ca84075fa83b725564bee10f6bc869c0ec4')
ld=J('15516103652_pairs.json','eff38d47b1b863d3f499fca9013935a1a89a848617a4ad1282957dff7f5a5b12')
assert len(a)==7 and len(ld)==504
las={'EAS':T('15927270787_regional_source.tsv','eca7cd381af54883043dd2d7368fe09761240b1afdbe38267195897b1d2ad545'),'EUR':T('15927135726_regional_source.tsv','dc61b3978a87634e5438e516834e277d20986f624fa833f4e96351690701a127')}
q=T('15921149285_target_chr10.tsv','5436efcaf1cdf8145b94291eb62e7ffcda483a2070de4366de300a0e04f37119')
def k(x,pos,ea,oa):return (int(x[pos]),*sorted([x[ea],x[oa]]))
def canonical(x,ea,oa,betaf):return float(x[betaf]) if x[ea]<x[oa] else -float(x[betaf])
rows=[]
for x in a:
 key=tuple(x['key']);f=x['fields'];assert f[0]=='CCNY' and len(f)==16 and key[0]==int(f[11])
 r={'key':key,'rsid_candidate':x['rsid_candidate'],'event':f[5],'cell_file':x['cell_file'],'source_selected_raw_p':float(f[13]),'LAS':{},'Haglund':{}}
 for pop,rr in las.items():
  found=[y for y in rr if k(y,'base_pair_location','effect_allele','other_allele')==key]
  exact=[y for y in found if x['rsid_candidate'] and y['rsid']==x['rsid_candidate'] and y['hm_code'] in ['10','11','12','13']]
  if len(exact)==1:
   y=exact[0];b=canonical(y,'effect_allele','other_allele','beta');s=float(y['standard_error']);assert s>0
   r['LAS'][pop]={'status':'STRICT_RSID_COORD_ALLELE','canonical_effect_allele':key[1],'beta':b,'SE':s,'p':float(y['p_value']),'frozen':y['in_frozen_intersection']=='1'}
  else:r['LAS'][pop]={'status':'HOLD_NO_UNIQUE_STRICT_ID','coordinate_allele_matches':len(found),'source_rsids':[y['rsid'] for y in found]}
 for gene in ['CCNY','CCNY-AS1','FZD8']:
  found=[y for y in q if y['gene']==gene and k(y,'position','effect_allele','other_allele')==key and x['rsid_candidate'] and y['SNP']==x['rsid_candidate']]
  if len(found)==1:
   y=found[0];r['Haglund'][gene]={'status':'MATCH','beta_canonical':canonical(y,'effect_allele','other_allele','beta'),'p':float(y['p.value']),'FDR':float(y['FDR'])}
  else:r['Haglund'][gene]={'status':'NO_UNIQUE_EXTRACTED_ROW'}
 rows.append(r)
# Cross-release LD reproducibility using same key, retaining missingness.
pairs={}
for x in ld:
 key=(x['ancestry'],x['gwas_rsid'],tuple(x['qtl_key']))
 d=pairs.setdefault(key,{});assert x['release'] not in d;d[x['release']]=x
assert len(pairs)==252 and all(set(v)=={'phase3','30x'} for v in pairs.values())
ls={}
for pop in ['EAS','EUR']:
 v=[x for k,x in pairs.items() if k[0]==pop];m=[x for x in v if all(y['status']=='MATCHED' for y in x.values())]
 diff=[abs(x['phase3']['r2']-x['30x']['r2']) for x in m]
 ls[pop]={'pairs':len(v),'both_matched':len(m),'both_missing':sum(all(y['status']!='MATCHED' for y in x.values()) for x in v),'one_release_only':len(v)-len(m)-sum(all(y['status']!='MATCHED' for y in x.values()) for x in v),'median_abs_r2_delta':statistics.median(diff),'max_abs_r2_delta':max(diff),'both_r2_ge_0.8':sum(all(y['r2']>=.8 for y in x.values()) for x in m),'threshold_disagreement':sum((x['phase3']['r2']>=.8)!=(x['30x']['r2']>=.8) for x in m)}
# jaxQTL source-only fine-map characterization; explicit b37, no GRCh38 overlap.
jax=J('15862378565_report.json','db1ba66e186743f003f4b06c8b20317b1dbbeb737d9093cf36f7e2a76a594e3c')
jr=[];sets={}
for t in jax['targets']:
 b=read(p,'15862378565_'+t['name'],t['sha256']);v=list(csv.DictReader(gzip.decompress(b).decode().splitlines(),delimiter='\t'))
 assert len(v)==t['rows']==1409 and all(x['snp'].endswith('_b37') for x in v)
 assert len({x['snp'] for x in v})==len(v)
 for x in v:assert 0<=float(x['pip'])<=1
 cell=t['name'].split('.')[1];cs={x['snp'] for x in v if x['cs1']=='1'};sets[cell]=cs
 lead=max(v,key=lambda x:float(x['pip']))
 jr.append({'cell':cell,'rows':len(v),'max_PIP':float(lead['pip']),'lead_b37':lead['snp'],'cs1_count':len(cs),'sum_PIP':sum(float(x['pip']) for x in v),'lead_in_cs1':lead['snp'] in cs})
# Pairwise CS overlap, not replication because same study.
over=[]
for i,c in enumerate(sorted(sets)):
 for e in sorted(sets)[i+1:]:
  u=sets[c]|sets[e];over.append({'cells':[c,e],'intersection':len(sets[c]&sets[e]),'union':len(u),'jaccard':len(sets[c]&sets[e])/len(u) if u else None})
out={'scope':'cross-tissue candidate integration; selected evidence only; no formal coloc','AIDA_rows':rows,'AIDA_summary':{'selected_rows':len(rows),'LAS_matches':{pop:sum(r['LAS'][pop]['status']=='STRICT_RSID_COORD_ALLELE' for r in rows) for pop in las},'Haglund_matches':{gene:sum(r['Haglund'][gene]['status']=='MATCH' for r in rows) for gene in ['CCNY','CCNY-AS1','FZD8']},'Haglund_FDR_lt_005':sum(v.get('FDR',1)<.05 for r in rows for v in r['Haglund'].values())},'cross_release_LD':ls,'jaxQTL_b37_source_only':jr,'jaxQTL_CS_pairs':over,'limitations':['AIDA is threshold-selected mixed-ancestry splicing data; source allele effect direction, SE and N unverified. No signed sQTL effect or cross-tissue direction inference.','LD releases share reference participants; cross-release agreement is technical stability, not independent replication.','jaxQTL gene ID ENSG00000271335 preserved without assuming gene-symbol equivalence; b37 coordinates not joined to GRCh38. CS flag cs1==1 used literally; PIP is source-reported.','No CKB or HAEC regional nominal eQTL matrix available in these extracted artifacts; no inference of absent association.']}
b=json.dumps(out,sort_keys=True,indent=2,allow_nan=False).encode();outpath.write_bytes(b);assert outpath.read_bytes()==b
print(json.dumps({'AIDA_summary':out['AIDA_summary'],'AIDA_rows':rows,'cross_release_LD':ls,'jaxQTL':jr,'CS_nonempty_pairs':sum(x['intersection']>0 for x in over),'CS_pairs':len(over)}));print('SHA256',sha(b))
