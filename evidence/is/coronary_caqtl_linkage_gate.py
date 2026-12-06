"""Readback of selected published coronary aggregate caQTL/E2G data.
Usage: python coronary_caqtl_linkage_gate.py INPUT_DIR OUTPUT_JSON
INPUT_DIR contains the five hash-pinned extracted reports from run 47628803288,
the author/GEO/directory reports, and prior reference_annotation_ld_adjudication.json.
No network, inference, or threshold changes in this analysis.
"""
import json, pathlib, sys, re, math, collections, hashlib
p=pathlib.Path(sys.argv[1]); output=pathlib.Path(sys.argv[2])
ids={'endothelium':15978598034,'fibroblast':15978717654,'myeloid':15979260137,'smc':15978054352,'dynamic':15978991822}
def load(a):return json.loads((p/f'{a}.json').read_bytes())
def overlap(a,b):return max(0,min(a[1],b[1])-max(a[0],b[0]))
def gap(a,b):return max(0,a[0]-b[1],b[0]-a[1])
def rowdict(t,x):
 assert len(t['columns'])==len(x['values']) and len(set(t['columns']))==len(t['columns'])
 return dict(zip(t['columns'],x['values']))
ref_file=p/'reference_annotation_ld_adjudication.json'
raw=ref_file.read_bytes();assert hashlib.sha256(raw).hexdigest()=='f157671f159411b6d675930849df8da2f39e8a7e568bd33f43335421f06d7093'
ref=json.loads(raw);regions={k:v['bounds'] for k,v in ref['regions'].items()}
fixed_anchors=set(ref['anchors'])|{'rs9418151'}
links=[];hits=[];den={};gates={}
for group,aid in ids.items():
 d=load(aid);assert d['group']==group and d['state']=='AGGREGATE_SCREEN_ONLY'
 for t in d['tables']:
  assert t['status']=='SCREEN_ONLY'
  if t['table'] in [6,8,10,14]:
   for x in t['selected']:
    r=rowdict(t,x);assert r['chr']=='chr10'
    if r['TargetGene'] not in {'CCNY','CCNY-AS1','FZD8'}:continue
    a,b=int(r['start']),int(r['end']);assert a<b
    links.append({'group':group,'table':t['table'],'row':x['row'],'gene':r['TargetGene'],'peak':[a,b],'promoter':r['isSelfPromoter']=='True'})
  if t['table'] in [16,19,22,25]:
   cols=set(t['columns']);den[group]={'table':t['table'],'reported_significant_rows':t['rows'],'selected_rows':len(t['selected']),'source_sha256':t['source_sha256']}
   gates[group]={'variant_identity_fields':{'chrom','pos','ref','alt','rsID'}<=cols,'pvalue_field':'pval' in cols,'frequency_fields':{'eur_MAF','eas_MAF'}<=cols,'explicit_beta_field':bool(cols&{'beta','effect_size','Estimate'}),'explicit_se_field':bool(cols&{'se','SE','standard_error','Std.Error'}),'per_association_n_field':bool(cols&{'n','N','sample_size'}),'nominal_cis_matrix':False,'cohort_ancestry_ld':False,'formal_coloc_eligible':False,'MR_eligible':False}
   for x in t['selected']:
    r=rowdict(t,x);m=re.fullmatch(r'chr10:(\d+):([ACGT]):([ACGT]);(rs\d+)',r['rsID']);f=re.fullmatch(r'chr10_(\d+)_(\d+)',r['fID'])
    assert m and f and r['chrom']=='10' and (int(m[1]),m[2],m[3])==(int(r['pos']),r['ref'],r['alt'])
    peak=list(map(int,f.groups()));assert peak[0]<peak[1]
    pos=int(m[1]);af={k:float(r[k]) for k in ['freq','eur_MAF','eas_MAF']};assert 0<=af['freq']<=1 and all(0<=af[k]<=.5 for k in ['eur_MAF','eas_MAF'])
    pv=float(r['pval']);q=float(r['Q']);assert 0<pv<=1 and 0<=q<=1
    hits.append({'group':group,'table':t['table'],'row':x['row'],'rsid':m[4],'position':pos,'ref':m[2],'alt':m[3],'peak':peak,'published_p':pv,'published_Q':q,'frequency':af,'abs_EAS_EUR_MAF_difference':abs(af['eas_MAF']-af['eur_MAF']),'fixed_anchor_exact_match':m[4] in fixed_anchors})
assert len(hits)==2 and len(links)==23 and sum(v['reported_significant_rows'] for v in den.values())==7811
pairs=[];fixed=[]
for h in hits:
 for l in links:
  pairs.append({'rsid':h['rsid'],'caqtl_group':h['group'],'e2g_group':l['group'],'gene':l['gene'],'e2g_peak':l['peak'],'same_cell':h['group']==l['group'],'peak_overlap_bp':overlap(h['peak'],l['peak']),'peak_gap_bp':gap(h['peak'],l['peak']),'variant_inside_e2g_literal_closed':l['peak'][0]<=h['position']<=l['peak'][1]})
 for name,r in regions.items():
  fixed.append({'rsid':h['rsid'],'region':name,'peak_overlap_bp':overlap(h['peak'],r),'peak_gap_bp':gap(h['peak'],r),'variant_inside_literal_closed':r[0]<=h['position']<=r[1],'variant_gap_bp':gap([h['position'],h['position']],r)})
author=load(15977804522);geo=load(15978740357);directory=load(15978871119)
assert author['state']=='INVENTORY_ONLY' and geo['state']=='INVENTORY_ONLY' and directory['state']=='DIRECTORY_ONLY'
members=[m['name'] for m in directory['members'] if 'caqtl' in m['name'].lower() or 'dynamicqtl' in m['name'].lower()]
summary={'caQTL_hits':len(hits),'E2G_target_rows':len(links),'pair_tests':len(pairs),'same_cell_pairs':sum(x['same_cell'] for x in pairs),'same_cell_peak_overlaps':sum(x['same_cell'] and x['peak_overlap_bp']>0 for x in pairs),'all_peak_overlaps':sum(x['peak_overlap_bp']>0 for x in pairs),'variant_inside_any_target_peak':sum(x['variant_inside_e2g_literal_closed'] for x in pairs),'fixed_region_tests':len(fixed),'fixed_region_overlaps':sum(x['peak_overlap_bp']>0 for x in fixed),'fixed_anchor_matches':sum(x['fixed_anchor_exact_match'] for x in hits)}
out={'source_run':47628803288,'source_artifact_ids':ids,'source_metadata_artifacts':[15977804522,15978740357,15978871119],'denominators':den,'summary':summary,'hits':hits,'same_cell_nearest':[min((x for x in pairs if x['rsid']==h['rsid'] and x['same_cell']),key=lambda x:x['peak_gap_bp']) for h in hits],'cross_cell_nearest':[min((x for x in pairs if x['rsid']==h['rsid']),key=lambda x:x['peak_gap_bp']) for h in hits],'fixed_region_comparisons':fixed,'all_pair_comparisons':pairs,'eligibility':gates,'source_inventory':{'GEO_sample_accessions':geo['sample_count'],'GEO_supplementary_basenames':geo['supplementary_basenames'],'author_tree_truncated':author['tree_truncated'],'publisher_caqtl_dynamic_member_count':len(members),'publisher_caqtl_dynamic_members_all_significance_or_linkage_named':all(re.search(r'FDR|linked_genes',m,re.I) for m in members)},'limitations':['Only selected rows retained by source screening, not exhaustive nominal cis coverage; reported significant row totals are not tests performed.','Coordinates compared literally as published; assembly not independently authenticated, no cross-build inference. Peak overlap uses half-open intervals; variant point checks use closed intervals as conservative descriptive check.','B, IA and other model parameters not relabeled as signed GWAS-compatible beta; no SE imputation. MAF is not ALT AF. GEO sample accessions are not caQTL per-association sample size.','Cell-type overlap is not causality; no independent LAS replication or coloc.']}
b=json.dumps(out,indent=2,sort_keys=True,allow_nan=False).encode();output.write_bytes(b);assert output.read_bytes()==b
print(json.dumps({k:out[k] for k in ['summary','hits','same_cell_nearest','cross_cell_nearest','fixed_region_comparisons','eligibility','source_inventory']}));print('SHA256',hashlib.sha256(b).hexdigest())
