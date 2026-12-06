"""HAEC matched condition and regional LAS coverage using verified existing artifacts.
No presumed effect allele, no SE reconstruction, no treatment interaction test.
"""
import pathlib,sys,hashlib,json,csv,collections,math,gzip,statistics
p=pathlib.Path(sys.argv[1]);o=pathlib.Path(sys.argv[2]);g=p.parent/'is_caqtl_gwas_join_20261206'
sha=lambda b:hashlib.sha256(b).hexdigest()
def read(f,h):
 b=f.read_bytes();assert sha(b)==h,f.name;return b
def tsv(b):return list(csv.DictReader(b.decode('utf-8-sig').splitlines(),delimiter='\t'))
pins={'control':(15824333048,'86f5224a8d9db41c0ae50a7dc3054b81c6a06e4bd572d27256f1365e90dd8672','8015b8362eb1023d560093141499eff1ea9016b67dfd26a0f20dab4676a8e8bb'),'IL1B':(15825220230,'88ae2e8cb3a2eedcd4207acd8d5368fe70ef488256eeed6f1d64d6c52c0484db','3a1a07c3d9f5ad85d20ac01ce795ad1bb9594a19740cd9ce5cc499b9cb86356d')}
data={};reports={}
for label,(aid,h,jh) in pins.items():
 rep=json.loads(read(p/f'{aid}_report.json',jh));assert rep['status']==rep['source_pin']=='PASS' and rep['ragged']==0
 rows=tsv(read(p/f'{aid}_selected.tsv',h));assert len(rows)==rep['selected']==8917
 ix={}
 for x in rows:
  key=(x['SNP'],x['Gene'],x['Ref'],x['Alt']);assert key not in ix
  pass # heterogeneous source SNP tokens retained without inferred coordinates
  for k in ['Crude.pvalue','FDR','Beta']:x[k]=float(x[k]);assert math.isfinite(x[k])
  assert 0<=x['Crude.pvalue']<=1 and 0<=x['FDR']<=1
  ix[key]=x
 data[label]=ix;reports[label]=rep
assert set(data['control'])==set(data['IL1B'])
gwas={}
for pop,n,h in [('EAS','15927270787_regional_source.tsv','eca7cd381af54883043dd2d7368fe09761240b1afdbe38267195897b1d2ad545'),('EUR','15927135726_regional_source.tsv','dc61b3978a87634e5438e516834e277d20986f624fa833f4e96351690701a127')]:
 rr=tsv(read(g/n,h));idx=collections.defaultdict(list)
 for x in rr:
  if x['hm_code'] in ['10','11','12','13']:idx[x['rsid']].append(x)
 gwas[pop]=idx
# independently archived previous GRCh37/38 mapping; only exact coordinate and allele set.
prior=tsv(gzip.decompress(read(p.parent/'is_jaxqtl_20261205_bmem'/'joined_rows.tsv.gz','2918fb24520fbab8409b46247491612861842836643ddbf586971f1c72bf5693')))
map37=collections.defaultdict(set)
for x in prior:
 map37[(x['rsid'],int(x['GRCh37_pos']),''.join(sorted([x['ref37'],x['alt37']])))].add(int(x['GRCh38_pos']))
rows=[]
for key in sorted(data['control']):
 a,b=[data[l][key] for l in ['control','IL1B']];assert a['matched_gene']==b['matched_gene']
 if a['matched_gene'] not in ['CCNY','FZD8']:continue
 parts=a['SNP'].split(':');rs=parts[0];ref,alt=a['Ref'],a['Alt'];pair=''.join(sorted([ref,alt]));pos=int(parts[1]) if len(parts)==4 and parts[1].isdigit() and tuple(parts[2:])==(ref,alt) else None
 r={'rsid':rs,'source_position':pos,'source_token':a['SNP'],'coordinate_token_status':'PARSED' if pos is not None else 'UNVERIFIED','alleles':pair,'transcript':a['Gene'],'gene':a['matched_gene'],'control':{k:a[k] for k in ['Crude.pvalue','FDR','Beta']},'IL1B':{k:b[k] for k in ['Crude.pvalue','FDR','Beta']},'LAS':{}}
 for pop,ix in gwas.items():
  hits=[x for x in ix.get(rs,[]) if ''.join(sorted([x['effect_allele'],x['other_allele']]))==pair]
  if len(hits)!=1 or not rs.startswith('rs') or not rs[2:].isdigit() or len(pair)!=2 or any(x not in 'ACGT' for x in pair) or ref==alt:r['LAS'][pop]={'status':'NO_UNIQUE_RSID_ALLELE'};continue
  x=hits[0];pos38=int(x['base_pair_location'])
  status='LITERAL_POSITION_MATCH' if pos==pos38 else 'PRIOR_37_38_COORDINATE_MATCH' if map37.get((rs,pos,pair))=={pos38} else 'RSID_ALLELE_ONLY'
  r['LAS'][pop]={'status':status,'position38':pos38,'p':float(x['p_value']),'frozen':x['in_frozen_intersection']=='1'}
 rows.append(r)
assert len(rows)==8904
def summarize(a):
 return {'transcript_variant_rows':len(a),'distinct_rsids':len({x['rsid'] for x in a if x['rsid'].startswith('rs') and x['rsid'][2:].isdigit()}),'coordinate_token_unverified':sum(x['source_position'] is None for x in a),'transcripts':sorted({x['transcript'] for x in a}),'FDR_lt_005':{l:sum(x[l]['FDR']<.05 for x in a) for l in ['control','IL1B']},'both_FDR_lt_005':sum(all(x[l]['FDR']<.05 for l in ['control','IL1B']) for x in a),'raw_beta_same_sign':sum(x['control']['Beta']*x['IL1B']['Beta']>0 for x in a),'LAS':{pop:dict(collections.Counter(x['LAS'][pop]['status'] for x in a)) for pop in gwas},'min_p':{l:min((x[l]['Crude.pvalue'] for x in a),default=None) for l in ['control','IL1B']}}
summary={gene:summarize([r for r in rows if r['gene']==gene]) for gene in ['CCNY','FZD8']}
anchors=[r for r in rows if r['rsid'] in ['rs2767060','rs2767061','rs994544','rs875656','rs9418151']]
assert len(anchors)==6
out={'scope':'HAEC aggregate RNA release, paired transcript/variant keys; descriptive comparison only','source_reports':reports,'summary':summary,'anchors':anchors,'rows':rows,'limitations':['No authenticated effect allele or per-variant SE, N, QTL ancestry or LD; no formal coloc. Raw beta sign comparison assumes same coding across source conditions only, not GWAS effect alignment.','Literal position matches and prior GRCh37/38 crosswalk matches are separate from rsID-only matches. Source genome build not globally certified. Heterogeneous or allele-discordant source SNP tokens retained without a coordinate; rsID-only matches are not eligible.','Same donors possible; no treatment interaction test or independent molecular replication. Missing CCNY-AS1 reflects extraction aliases only.','Published FDR retained; no new multiple testing.']}
b=json.dumps(out,sort_keys=True,indent=2,allow_nan=False).encode();o.write_bytes(b);assert o.read_bytes()==b
print(json.dumps(summary));print('ANCHORS',json.dumps(anchors));print('SHA256',sha(b))
