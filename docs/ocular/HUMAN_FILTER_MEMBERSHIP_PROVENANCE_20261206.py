import csv,json,hashlib,statistics,pathlib,math
from collections import Counter
d=pathlib.Path(__import__('os').environ['TEMP'])/'master-glau-filter-provenance-20261206'
m=d.parent/'master-glau-47256253756'/'glau-gene-matrix-design'/'gene_lengthscaled_counts.tsv'
meta=m.parent/'ena_public_sample_metadata.tsv'
orig=d/'original'/'paired_ql.tsv'; rec=d/'reconstructed'/'reconstructed_ql.tsv'; wf=d/'original-workflow.yml'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return list(csv.DictReader(p.open(encoding='utf-8-sig'),delimiter='\t'))
assert sha(m)=='c46253d60b6160afe6823e15632dab457fda2e95e6a7973bd084192736001906'
w=wf.read_text(encoding='utf-8')
assert 'filterByExpr(y,group=interaction(m$treatment,m$responder))' in w
assert 'f7d9cd42ba62cfcff0036f5995ff33f576fcb49e3fb60bd8c34dc324755be0a0' in w
assert 'keep.lib.sizes=FALSE' in w
with m.open() as f:
 r=csv.reader(f,delimiter='\t'); header=next(r); data={row[0]:[float(x) for x in row[1:]] for row in r}
assert len(data)==41130 and len(header)==17
groups=Counter((x['sample_alias'][-3:],x['experiment_title']) for x in rd(meta))
assert sorted(groups.values())==[4,4,4,4],groups
libs=[math.fsum(v[i] for v in data.values()) for i in range(16)]
med=statistics.median(libs); cutoff=10/med*1e6
passes={g for g,v in data.items() if sum(x/l*1e6>=cutoff-1e-14 for x,l in zip(v,libs))>=4 and math.fsum(v)>=15-1e-14}
a=rd(orig); b=rd(rec); A={x['gene_id'] for x in a}; B={x['gene_id'] for x in b}
summary={x['metric']:x['value'] for x in rd(d/'original'/'ql_summary.tsv')}
result={'task':'MD-01','scope':'independent arithmetic reconstruction of original filterByExpr default membership; no new DE or scientific replication','source_commit':'086c2b1687f6c62820cddaa42787cb457eccaaa5','source_artifacts':[15804921082,15819865143,15928984027],'file_sha256':{p.name:sha(p) for p in [m,meta,orig,rec,wf]},'original_summary':summary,'matrix_genes':len(data),'group_sizes':sorted(groups.values()),'median_library_size':med,'cpm_cutoff':cutoff,'minimum_samples':4,'min_total_count':15,'calculated_retained':len(passes),'archived_retained':len(A),'reconstructed_retained':len(B),'calculated_only':sorted(passes-A),'archived_only':sorted(A-passes),'archived_reconstructed_set_difference':len(A^B),'status':'PASS_FILTER_MEMBERSHIP' if passes==A==B and len(A)==17420 else 'HOLD_FILTER_MEMBERSHIP','scientific_status':'HOLD'}
out=d/'filter_membership_provenance.json'; out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps(result,indent=2)); print('report_sha256',sha(out))

