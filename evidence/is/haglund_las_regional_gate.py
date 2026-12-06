"""Offline, conditional ABF diagnostic, not formal coloc.
Usage: python haglund_las_regional_gate.py INPUT_DIR OUTPUT_JSON
Exact rsID+chr+position+unordered alleles, no strand inference; all predefined
gene/population combinations; fixed regional window; no adaptive thresholds.
"""
import csv,json,math,pathlib,hashlib,sys,collections,itertools,statistics
p=pathlib.Path(sys.argv[1]); outpath=pathlib.Path(sys.argv[2])
def sha(b):return hashlib.sha256(b).hexdigest()
def read(n,h):
 b=(p/n).read_bytes();assert sha(b)==h,n
 return list(csv.DictReader(b.decode('utf-8-sig').splitlines(),delimiter='\t'))
spec={'EAS':('15927270787_regional_source.tsv','eca7cd381af54883043dd2d7368fe09761240b1afdbe38267195897b1d2ad545',1924),'EUR':('15927135726_regional_source.tsv','dc61b3978a87634e5438e516834e277d20986f624fa833f4e96351690701a127',1992)}
q=read('15921149285_target_chr10.tsv','5436efcaf1cdf8145b94291eb62e7ffcda483a2070de4366de300a0e04f37119');assert len(q)==7445
lo,hi=35333363,36333363
def key(rs,c,pos,ea,oa):
 if not rs.startswith('rs') or not rs[2:].isdigit() or c not in ('10','chr10') or ea not in 'ACGT' or oa not in 'ACGT' or len(ea)!=1 or len(oa)!=1 or ea==oa:return None
 return rs,int(pos),''.join(sorted([ea,oa]))
def logbf(b,se,w):
 v=se*se;r=w/(v+w);return .5*(math.log1p(-r)+r*(b/se)**2)
def lse(x):
 m=max(x);return m+math.log(math.fsum(math.exp(v-m) for v in x))
def abf(a,b,p12,wq):
 # explicit distinct ordered pairs, stable O(n) formula with independent brute-force test
 l1=[logbf(x['g_beta'],x['g_se'],.04) for x in a];l2=[logbf(x['q_beta'],x['q_se'],wq) for x in a]
 s1,s2=lse(l1),lse(l2);s12=lse([x+y for x,y in zip(l1,l2)])
 delta=math.exp(s12-s1-s2);assert 0<=delta<1
 h=[0,math.log(1e-4)+s1,math.log(1e-4)+s2,math.log(1e-8)+s1+s2+math.log1p(-delta),math.log(p12)+s12]
 norm=lse(h);pp=[math.exp(v-norm) for v in h];assert abs(sum(pp)-1)<1e-10
 return {'n':len(a),'p1':1e-4,'p2':1e-4,'p12':p12,'W_LAS':.04,'W_eQTL_raw_scale':wq,'PP':dict(zip(['H0','H1','H2','H3','H4'],pp))}
# numeric self-tests: H3 complement equals brute force; null ABF is <1
u=[.1,.2,-.3];v=[.5,-.2,.7]
assert abs(math.exp(lse(u)+lse(v))-math.exp(lse([x+y for x,y in zip(u,v)]))-sum(math.exp(x+y) for i,x in enumerate(u) for j,y in enumerate(v) if i!=j))<1e-12
assert logbf(0,1,.04)<0
g={};gmeta={}
for pop,(n,h,nrows) in spec.items():
 rows=read(n,h);assert len(rows)==nrows
 d=collections.defaultdict(list);cnt=collections.Counter()
 for x in rows:
  k=key(x['rsid'],x['chromosome'],x['base_pair_location'],x['effect_allele'],x['other_allele'])
  if k is None:cnt['identity_invalid']+=1;continue
  if not lo<=k[1]<=hi:cnt['outside']+=1;continue
  if x['hm_code'] not in {'10','11','12','13'}:cnt['non_strict']+=1;continue
  b,se,af,pv=map(float,[x['beta'],x['standard_error'],x['effect_allele_frequency'],x['p_value']])
  if not(math.isfinite(b) and math.isfinite(se) and se>0 and 0<=af<=1 and 0<pv<=1):cnt['numeric_invalid']+=1;continue
  d[k].append(x)
 g[pop]={k:v[0] for k,v in d.items() if len(v)==1}
 gmeta[pop]={'source_rows':len(rows),'strict_unique':len(g[pop]),'duplicate_keys':sum(len(v)>1 for v in d.values()),'excluded':dict(cnt)}
out={'scope':'conditional intersection-only ABF diagnostic; NOT formal colocalization','window_literal':[lo,hi],'sources':spec,'GWAS':gmeta,'genes':{},'limitations':['Same LAS discovery; no independent replication.','Haglund Zenodo 15528124 source reports hg38, REF effect allele, MatrixEQTL t-stat and slope; SE=abs(beta/t) is conditional. Brain postmortem endothelial eQTL, not coronary or HAEC.','391 overall participants does not establish cell-type or variant-specific N, sample overlap or ancestry.','ABF priors on raw eQTL scale are illustrative sensitivity, not calibrated to unknown trait variance. Single causal signal assumed, not tested; no cohort LD.','Fixed one-Mb LAS window is not full gene cis coverage; intersection-only posteriors cannot establish or exclude colocalization.','No threshold tuning or candidate promotion.']}
for gene in ['CCNY','CCNY-AS1','FZD8']:
 allq=[x for x in q if x['gene']==gene];d=collections.defaultdict(list);cnt=collections.Counter()
 for x in allq:
  k=key(x['SNP'],x['chrom'],x['position'],x['effect_allele'],x['other_allele'])
  if k is None:cnt['identity_invalid']+=1;continue
  if not lo<=k[1]<=hi:cnt['outside_window']+=1;continue
  b,t,se,pv,fdr=map(float,[x['beta'],x['t.stat'],x['SE_reconstructed'],x['p.value'],x['FDR']])
  if not (all(math.isfinite(z) for z in [b,t,se,pv,fdr]) and t!=0 and se>0 and abs(b/t-se)<1e-9 and x['SE_status']=='conditional_same_model' and 0<pv<=1 and 0<=fdr<=1):cnt['numeric_invalid']+=1;continue
  d[k].append(x)
 Q={k:v[0] for k,v in d.items() if len(v)==1};common=set(Q)&set(g['EAS'])&set(g['EUR'])
 rec={'source_gene_rows':len(allq),'qtl_window_unique':len(Q),'duplicate_keys':sum(len(v)>1 for v in d.values()),'excluded':dict(cnt),'common_both_populations':len(common),'populations':{}}
 for pop,G in g.items():
  K=set(Q)&set(G);rows=[]
  for k in sorted(K):
   x,y=G[k],Q[k]; qb=float(y['beta']);qb=qb if x['effect_allele']==y['effect_allele'] else -qb
   rows.append({'key':list(k),'g_beta':float(x['beta']),'g_se':float(x['standard_error']),'g_p':float(x['p_value']),'q_beta':qb,'q_se':float(y['SE_reconstructed']),'q_p':float(y['p.value']),'q_fdr':float(y['FDR']),'frozen':x['in_frozen_intersection']=='1','palindromic':k[2] in ['AT','CG']})
  variants={'exact_population':rows,'common_both': [x for x in rows if tuple(x['key']) in common],'nonpalindromic_common':[x for x in rows if tuple(x['key']) in common and not x['palindromic']]}
  scans={}
  for name,a in variants.items():
   if len(a)<2:scans[name]={'n':len(a),'status':'HOLD_INSUFFICIENT_ROWS'};continue
   vals=[abf(a,None,p12,wq) for p12,wq in itertools.product([1e-6,1e-5],[.04,.16])]
   scans[name]={'n':len(a),'qtl_fdr_lt_005':sum(x['q_fdr']<.05 for x in a),'LAS_lead':min(a,key=lambda x:x['g_p']),'QTL_lead':min(a,key=lambda x:x['q_p']),'scenarios':vals}
  rec['populations'][pop]={'overlap':len(K),'fraction_qtl_window':len(K)/len(Q) if Q else None,'fraction_gwas_strict':len(K)/len(G),'frozen_overlap':sum(x['frozen'] for x in rows),'scans':scans,'rows':rows}
 out['genes'][gene]=rec
raw=json.dumps(out,indent=2,sort_keys=True,allow_nan=False).encode();outpath.write_bytes(raw);assert outpath.read_bytes()==raw
summary={}
for gene,r in out['genes'].items():
 summary[gene]={k:v for k,v in r.items() if k!='populations'}
 summary[gene]['populations']={pop:{'overlap':a['overlap'],'fraction_qtl_window':a['fraction_qtl_window'],'fraction_gwas_strict':a['fraction_gwas_strict'],'frozen_overlap':a['frozen_overlap'],'scans':{s:{'n':v['n'],'qtl_fdr_lt_005':v.get('qtl_fdr_lt_005'),'LAS_lead':v.get('LAS_lead',{}).get('key'),'QTL_lead':v.get('QTL_lead',{}).get('key'),'H4':[t['PP']['H4'] for t in v.get('scenarios',[])],'default_PP':v.get('scenarios',[{},{}])[-1].get('PP')} for s,v in a['scans'].items()}} for pop,a in r['populations'].items()}
print(json.dumps({'GWAS':gmeta,'genes':summary}));print('SHA256',sha(raw))
