"""Cross-tissue HAEC/Haglund/AIDA exact-key comparison, using pinned prior coordinate mapping.
No effect direction alignment across assays, no interaction, no new tests.
"""
import pathlib,sys,json,hashlib,csv,gzip,collections,statistics,math
p=pathlib.Path(sys.argv[1]);o=pathlib.Path(sys.argv[2]);root=p.parent
sha=lambda b:hashlib.sha256(b).hexdigest()
def read(f,h):
 b=f.read_bytes();assert sha(b)==h,f.name;return b
def tsv(b):return list(csv.DictReader(b.decode('utf-8-sig').splitlines(),delimiter='\t'))
h=json.loads(read(p/'haec_rna_condition_las.json','0677de44090b22097a330eb62a1a96fa54f89e0e40b5f962d356cf34c5b0fc02'))
q=tsv(read(root/'is_caqtl_gwas_join_20261206'/'15921149285_target_chr10.tsv','5436efcaf1cdf8145b94291eb62e7ffcda483a2070de4366de300a0e04f37119'))
a=json.loads(read(root/'is_cross_tissue_20261206'/'cross_tissue_selected_evidence.json','6c2b5e337f89cb3bd48772f2872b616f28b34aed6ba91cd4414a21fbfa85360b'))
m=tsv(gzip.decompress(read(root/'is_jaxqtl_20261205_bmem'/'joined_rows.tsv.gz','2918fb24520fbab8409b46247491612861842836643ddbf586971f1c72bf5693')))
assert len(h['rows'])==8904 and len(q)==7445 and len(a['AIDA_rows'])==7
mapping=collections.defaultdict(set)
for x in m:
 mapping[(x['rsid'],int(x['GRCh37_pos']),''.join(sorted([x['ref37'],x['alt37']])))].add(int(x['GRCh38_pos']))
idx=collections.defaultdict(list);rsidx=collections.defaultdict(list)
for x in q:
 if x['gene'] not in ['CCNY','FZD8']:continue
 pair=''.join(sorted([x['effect_allele'],x['other_allele']]))
 if len(pair)!=2 or any(c not in 'ACGT' for c in pair) or pair[0]==pair[1]:continue
 idx[(x['gene'],x['SNP'],int(x['position']),pair)].append(x)
 rsidx[(x['gene'],x['SNP'],pair)].append(x)
rows=[]
for x in h['rows']:
 gene,rs,pair,pos=x['gene'],x['rsid'],x['alleles'],x['source_position']
 mm=mapping.get((rs,pos,pair),set())
 cand=rsidx.get((gene,rs,pair),[])
 y=None;pos38=None
 if len(mm)==1:
  pos38=next(iter(mm));exact=idx.get((gene,rs,pos38,pair),[])
  if len(exact)==1:y=exact[0];status='PRIOR_COORDINATE_AND_ALLELE'
  else:status='NO_UNIQUE_HAGLUND_AT_MAPPED_POSITION'
 elif len(cand)==1:status='RSID_ALLELE_ONLY'
 elif len(cand)>1:status='AMBIGUOUS_RSID_ALLELE'
 else:status='NO_RSID_ALLELE'
 r={'gene':gene,'rsid':rs,'HAEC_token':x['source_token'],'alleles':pair,'mapped_position38':pos38,'status':status,'HAEC_control_FDR':x['control']['FDR'],'HAEC_IL1B_FDR':x['IL1B']['FDR'],'HAEC_control_p':x['control']['Crude.pvalue'],'HAEC_IL1B_p':x['IL1B']['Crude.pvalue'],'Haglund':{'p':float(y['p.value']),'FDR':float(y['FDR'])} if y else None,'LAS':x['LAS']}
 rows.append(r)
def summary(v):
 e=[x for x in v if x['Haglund'] is not None]
 return {'n':len(v),'status':dict(collections.Counter(x['status'] for x in v)),'matched':len(e),'Haglund_nominal':sum(x['Haglund']['p']<.05 for x in e),'Haglund_FDR_lt_005':sum(x['Haglund']['FDR']<.05 for x in e),'Haglund_min_p':min((x['Haglund']['p'] for x in e),default=None),'LAS_coordinate_matched':{pop:sum(x['LAS'][pop]['status']=='PRIOR_37_38_COORDINATE_MATCH' for x in e) for pop in ['EAS','EUR']},'LAS_nominal_among_cross_tissue_exact':{pop:sum(x['LAS'][pop]['status']=='PRIOR_37_38_COORDINATE_MATCH' and x['LAS'][pop]['p']<.05 for x in e) for pop in ['EAS','EUR']}}
groups={}
for gene in ['CCNY','FZD8']:
 v=[x for x in rows if x['gene']==gene]
 groups[gene]={'all':summary(v),'IL1B_FDR_lt_005':summary([x for x in v if x['HAEC_IL1B_FDR']<.05]),'control_FDR_lt_005':summary([x for x in v if x['HAEC_control_FDR']<.05])}
aida=[]
for x in a['AIDA_rows']:
 pos,*al=x['key'];pair=''.join(sorted(al));rs=x['rsid_candidate']
 for gene in ['CCNY','FZD8']:
  v=[r for r in rows if r['gene']==gene and r['rsid']==rs and r['alleles']==pair]
  exact=[r for r in v if r['mapped_position38']==pos]
  status='EXACT_MAPPED' if len(exact)==1 else 'RSID_ALLELE_ONLY' if len(v)==1 and v[0]['mapped_position38'] is None else 'NO_UNIQUE_MATCH'
  r=exact[0] if status=='EXACT_MAPPED' else None
  aida.append({'rsid':rs,'pos38':pos,'gene':gene,'status':status,'HAEC_control_FDR':r['HAEC_control_FDR'] if r else None,'HAEC_IL1B_FDR':r['HAEC_IL1B_FDR'] if r else None,'Haglund':r['Haglund'] if r else None,'AIDA_p':x['source_selected_raw_p']})
assert len(aida)==14
out={'scope':'cross-tissue candidate evidence, prior exact coordinate mapping only','summary':groups,'AIDA_crosswalk':aida,'AIDA_status':dict(collections.Counter(x['status'] for x in aida)),'rows':rows,'limitations':['HAEC and Haglund are different endothelial contexts; no independent replication or treatment interaction claim. Source effect allele not authenticated, no cross-assay signed effect comparison.','Prior coordinate map is incomplete; rsID/allele only matches not promoted. Missing rows are not biological negatives.','AIDA splicing differs from gene-expression phenotype, selected data only; no formal coloc. Published FDR retained, no new tests.']}
b=json.dumps(out,sort_keys=True,indent=2,allow_nan=False).encode();o.write_bytes(b);assert o.read_bytes()==b
print(json.dumps({'summary':groups,'AIDA_status':out['AIDA_status'],'AIDA_crosswalk':aida}));print('SHA256',sha(b))
