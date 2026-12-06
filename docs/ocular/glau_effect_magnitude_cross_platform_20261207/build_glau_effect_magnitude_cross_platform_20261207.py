import hashlib,json,gzip,html,math
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
P=Path.cwd()
def pin(n,h):
 p=P/n;assert hashlib.sha256(p.read_bytes()).hexdigest()==h,(n,'digest mismatch');return p
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
d=pd.read_csv(pin('glau_16h_official_5pair_verified_20261206.tsv.gz','60727e3aedf74ad5706f2b73f32c315585f2285f5a014d919dc7b8b6f3ccd9d9'),sep='\t',index_col=0)
d.index=d.index.str.split('.').str[0];assert len(d)==16052 and d.index.is_unique
c=json.loads(pin('glau_16h_cross_evidence_20261206.json','8addeb84070a8b77cddad8bc55aec2e9f78f3dd0ebba7142754882cef981ec56').read_text())
u=pd.read_csv(pin('glau_cross_platform_orthology_union_20261206.tsv','f3a58a2812949bd7e4325a9884e7d10fd6964467e3997e03278c10072d743b80'),sep='\t').set_index('human_id');assert len(u)==288 and u.index.is_unique and (u.status=='PASS').all()
e=pd.read_csv(pin('glau_16h_ecm16_bovine_direction_20261206_ecm.tsv','f240cc7183d2368bec80131ce741c0531d05978996d2031f506a46f0099a469c'),sep='\t').set_index('gene_id');assert len(e)==16 and e.index.is_unique
p=pd.read_csv(pin('glau_provenance_and_threshold_20261207/effect_threshold_sensitivity.tsv','3b522c88aed08018c9454392923602abe2ee1b2873acd98f9fc210f6f75fe7de'),sep='\t')
core=(d.primary_FDR<.05)&(d.secondary_FDR<.05)&(d.primary_logFC*d.secondary_logFC>0)&d.all_LOO_FDR05_same_sign
same=core&d.fixed1438&(d.primary_logFC*d.discovery_logFC>0)
opp=core&d.fixed1438&(d.primary_logFC*d.discovery_logFC<0)
assert (core.sum(),same.sum(),opp.sum())==(612,155,4)
a=d.loc[same|opp].copy();a['direction_class']=np.where(a.primary_logFC*a.discovery_logFC>0,'same','opposite')
a['minimum_abs_logFC']=np.minimum(abs(a.primary_logFC),abs(a.discovery_logFC));a['both_abs_ge1']=a.minimum_abs_logFC>=1;a['both_abs_ge2']=a.minimum_abs_logFC>=2
assert (a.loc[a.direction_class=='same','both_abs_ge1'].sum(),a.loc[a.direction_class=='same','both_abs_ge2'].sum())==(58,11)
records={v['gene_id']:v for k in ['shared155','opposite4'] for v in c['arrays'][k]['records']}
assert len(records)==139
a['array_symbol']=[records.get(g,{}).get('symbol','') for g in a.index]
a['array_eligible']=a.index.isin(records)
for i,k in enumerate(['GSE16643','GSE124114','GSE65240']):a[k+'_mean_effect']=[records[g]['array_means'][i] if g in records else np.nan for g in a.index]
a['array_all3_means_same']=[records.get(g,{}).get('all_study_means_same_16h',False) for g in a.index]
a['array_all7_units_same']=[records.get(g,{}).get('all7_units_same_16h',False) for g in a.index]
a['ECM16']=a.index.isin(e.index)
gmt=pin('discovery_pathway/analyzed_gene_sets.gmt.gz','e1ee713ae77dca8d4a2751bcb4880dda5b34546c3740617a9d2d2af14c899210')
terms={}
with gzip.open(gmt,'rt',encoding='utf8') as f:
 for l in f:
  k,desc,*gs=l.rstrip('\n').split('\t')
  if k in ['GO:0007155','GO:0071345']:terms[k]=set(gs)
assert len(terms)==2
for k,gs in terms.items():a[k]=a.index.isin(gs)
a['bovine_mapping']=a.index.isin(u.index)
cols=['bovine_id','avg_base_effect','avg_adjusted_effect','N_base_effect','N_adjusted_effect','avg_base_all7_dir','avg_adjusted_all7_dir','N_base_all7_dir','N_adjusted_all7_dir','avg_base_all7_sig_dir','avg_adjusted_all7_sig_dir','N_base_all7_sig_dir','N_adjusted_all7_sig_dir']
a=a.join(u[cols],how='left')
a['bovine_tested']=a.avg_base_effect.notna()&a.avg_adjusted_effect.notna()&a.N_base_effect.notna()&a.N_adjusted_effect.notna()
for k in ['avg','N']:
 a[k+'_all14_dir']=a[k+'_base_all7_dir'].eq(True)&a[k+'_adjusted_all7_dir'].eq(True)
 a[k+'_all14_sig_dir']=a[k+'_base_all7_sig_dir'].eq(True)&a[k+'_adjusted_all7_sig_dir'].eq(True)
a['both_contrasts_all14_dir']=a.avg_all14_dir&a.N_all14_dir
# compare strongest subset with disjoint residual, not independent inference
stats={}
for n,mask in [('same155',a.direction_class=='same'),('ge1_58',(a.direction_class=='same')&a.both_abs_ge1),('ge2_11',(a.direction_class=='same')&a.both_abs_ge2),('lt1_97',(a.direction_class=='same')&~a.both_abs_ge1),('ge1_lt2_47',(a.direction_class=='same')&a.both_abs_ge1&~a.both_abs_ge2),('opposite4',a.direction_class=='opposite')]:
 z=a.loc[mask];st={'n':len(z),'up16h':int((z.primary_logFC>0).sum()),'down16h':int((z.primary_logFC<0).sum()),'array_mapped':int(z.array_eligible.sum()),'array_all3':int(z.array_all3_means_same.sum()),'array_all7':int(z.array_all7_units_same.sum()),'bovine_mapped':int(z.bovine_mapping.sum()),'bovine_tested':int(z.bovine_tested.sum()),'bovine_avg_all14':int(z.avg_all14_dir.sum()),'bovine_N_all14':int(z.N_all14_dir.sum()),'both_bovine_contrasts_all14':int(z.both_contrasts_all14_dir.sum()),'bovine_avg_all14_sig':int(z.avg_all14_sig_dir.sum()),'bovine_N_all14_sig':int(z.N_all14_sig_dir.sum()),'array7_and_bovine_both':int((z.array_all7_units_same&z.both_contrasts_all14_dir).sum()),'ECM16':int(z.ECM16.sum()),'adhesion':int(z['GO:0007155'].sum()),'cytokine':int(z['GO:0071345'].sum()),'either_GO':int((z['GO:0007155']|z['GO:0071345']).sum())}
 stats[n]=st
assert stats['same155']['array_all7']==79 and stats['same155']['bovine_tested']==45 and stats['same155']['bovine_avg_all14']==29
tag='glau_effect_magnitude_cross_platform_20261207';out=P/tag;assert not out.exists();out.mkdir()
a.sort_values(['direction_class','minimum_abs_logFC'],ascending=[False,False]).to_csv(out/'gene_evidence.tsv',sep='\t',na_rep='NA')
pd.DataFrame(stats).T.to_csv(out/'strata_summary.tsv',sep='\t')
strong=a[(a.direction_class=='same')&a.both_abs_ge2].sort_values('minimum_abs_logFC',ascending=False)
sc=['array_symbol','discovery_logFC','primary_logFC','minimum_abs_logFC','array_eligible','array_all7_units_same','bovine_mapping','bovine_tested','avg_all14_dir','N_all14_dir','ECM16','GO:0007155','GO:0071345']
strong[sc].to_csv(out/'large_effect11.tsv',sep='\t',na_rep='NA')
# Non-inferential supplement, generated from actual data.
lines=['# Supplement: effect magnitude and cross-platform evidence','', 'Exploratory stratification of the frozen 155 concordant and four discordant genes. No threshold is substituted for the primary FDR or robustness rule. Both datasets are in the same publication, with time and site confounded. Missing mappings are not negative replication results.','', '| Stratum | Genes | Array all seven / mapped | Bovine avg all14 / tested | Bovine N all14 / tested | Both contrasts all14 | ECM16 | Cell adhesion | Cytokine response |','|---|---:|---:|---:|---:|---:|---:|---:|---:|']
for k,s in stats.items():lines.append(f"| {k} | {s['n']} | {s['array_all7']}/{s['array_mapped']} | {s['bovine_avg_all14']}/{s['bovine_tested']} | {s['bovine_N_all14']}/{s['bovine_tested']} | {s['both_bovine_contrasts_all14']} | {s['ECM16']} | {s['adhesion']} | {s['cytokine']} |")
lines+=['','The high-magnitude subsets are selected from the same fitted estimates. No independent significance test or causal interpretation is asserted. Bovine unstranded sensitivity and donor identity remain unresolved. All 159 genes are preserved in gene_evidence.tsv. The 11-gene table is a magnitude sensitivity subset, not a proposed biomarker panel.']
(out/'supplement.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
res={'scope':'Descriptive effect-size strata, fixed 155+4 retained. Existing crosswalk and effects only; no new DE or orthology inference. No inferential comparison of post-hoc nested groups.','parent':'23fac9f3fbc458cdbfd5f5bdad73c012e254869d','stats':stats,'large11':[{ 'id':g,'symbol':r.array_symbol,'day7':float(r.discovery_logFC),'hour16':float(r.primary_logFC),'array7':bool(r.array_all7_units_same),'bovine_both':bool(r.both_contrasts_all14_dir)} for g,r in strong.iterrows()],'outputs':{f.name:sha(f) for f in out.iterdir()}}
(out/'manifest.json').write_text(json.dumps(res,indent=2),encoding='utf8')
print('RESULT',json.dumps(res),flush=True)

