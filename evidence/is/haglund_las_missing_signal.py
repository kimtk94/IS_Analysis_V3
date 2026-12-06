"""Assess missing signal coverage in the fixed regional join; no new association tests."""
import pathlib,sys,json,csv,hashlib,math,collections
p=pathlib.Path(sys.argv[1]);outpath=pathlib.Path(sys.argv[2])
def sha(b):return hashlib.sha256(b).hexdigest()
raw=(p/'haglund_las_regional_gate.json').read_bytes();assert sha(raw)=='e213fce38312b884ffe271ed0719f9d3fad61f8d6f2f43cc438f6cd4a710bbfc'
d=json.loads(raw)
def load(n,h):
 b=(p/n).read_bytes();assert sha(b)==h
 return list(csv.DictReader(b.decode('utf-8-sig').splitlines(),delimiter='\t'))
q=load('15921149285_target_chr10.tsv','5436efcaf1cdf8145b94291eb62e7ffcda483a2070de4366de300a0e04f37119')
def qkey(x):return (x['SNP'],int(x['position']),''.join(sorted([x['effect_allele'],x['other_allele']])))
def gkey(x):return (x['rsid'],int(x['base_pair_location']),''.join(sorted([x['effect_allele'],x['other_allele']])))
lo,hi=d['window_literal'];out={'scope':'fixed-window missing signal and lead coverage diagnostics; no new association testing','parent_sha256':sha(raw),'genes':{}}
for gene in ['CCNY','CCNY-AS1','FZD8']:
 a=[x for x in q if x['gene']==gene];w=[x for x in a if lo<=int(x['position'])<=hi]
 def brief(x):return {'key':qkey(x),'p':float(x['p.value']),'fdr':float(x['FDR'])}
 rec={'full_rows':len(a),'full_FDR_lt_005':sum(float(x['FDR'])<.05 for x in a),'full_lead':brief(min(a,key=lambda x:float(x['p.value']))) if a else None,'window_lead':brief(min(w,key=lambda x:float(x['p.value']))) if w else None,'populations':{}}
 for pop,(n,h,_) in d['sources'].items():
  g=load(n,h);r=d['genes'][gene]['populations'][pop];keys={tuple(x['key']) for x in r['rows']}
  strict=[x for x in g if x['hm_code'] in ['10','11','12','13'] and x['rsid'].startswith('rs') and x['rsid'][2:].isdigit() and x['effect_allele'] in ['A','C','G','T'] and x['other_allele'] in ['A','C','G','T'] and x['effect_allele']!=x['other_allele'] and lo<=int(x['base_pair_location'])<=hi]
  assert len(strict)==d['GWAS'][pop]['strict_unique']
  missq=[x for x in w if qkey(x) not in keys];missg=[x for x in strict if gkey(x) not in keys]
  topq=sorted(w,key=lambda x:float(x['p.value']))[:10];topg=sorted(strict,key=lambda x:float(x['p_value']))[:10]
  def gb(x):return {'key':gkey(x),'p':float(x['p_value'])}
  rec['populations'][pop]={'qtl_window_missing':len(missq),'GWAS_strict_missing':len(missg),'top10_qtl_retained':sum(qkey(x) in keys for x in topq),'top10_gwas_retained':sum(gkey(x) in keys for x in topg),'top10_qtl_denominator':len(topq),'top10_gwas_denominator':len(topg),'missing_qtl_min_p':brief(min(missq,key=lambda x:float(x['p.value']))) if missq else None,'missing_gwas_min_p':gb(min(missg,key=lambda x:float(x['p_value']))) if missg else None,'full_gwas_strict_lead_retained':gkey(topg[0]) in keys,'window_qtl_lead_retained':qkey(topq[0]) in keys if topq else None}
 out['genes'][gene]=rec
out['limitations']=['Top ten is a descriptive rank-coverage check only, not a significance filter or candidate selection.','Missing variants are not assumed to be null. Full extracted QTL gene rows need not equal all cis variants tested.']
b=json.dumps(out,indent=2,sort_keys=True,allow_nan=False).encode();outpath.write_bytes(b);assert outpath.read_bytes()==b
print(json.dumps(out));print('SHA256',sha(b))
