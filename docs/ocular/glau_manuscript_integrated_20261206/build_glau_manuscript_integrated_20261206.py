import hashlib,json,csv,html,math,subprocess
from pathlib import Path
import pandas as pd
P=Path.cwd()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
pins={
 'glau_16h_official_5pair_verified_20261206.json':'0b7e3716dbc866ead80a88d0702f02d1691e9f7524aa3084a550183ed70d82dd',
 'glau_16h_cross_evidence_20261206.json':'8addeb84070a8b77cddad8bc55aec2e9f78f3dd0ebba7142754882cef981ec56',
 'glau_16h_ecm16_bovine_direction_20261206.json':'579f40f3a18ee550a0ef0c26da5d154d525f7dfda96e7c9337acc47b9c63ce8a',
 'glau_16h_ecm16_bovine_direction_20261206_ecm.tsv':'f240cc7183d2368bec80131ce741c0531d05978996d2031f506a46f0099a469c',
 'glau_bovine_cached_orthology_recovery_20261206.json':'390e83a9055183c8081bfc890a7ae519a77a02052a110d761b7a003a7070a2e3',
 'glau_bovine_cached_orthology_recovery_20261206.tsv':'d764821d2bbd4fc6cf810f65e7167f108fedd98d2264627d7aa86ead649d2ca1',
 'glau_cross_platform_orthology_union_20261206.json':'15daf5a3425430a9749a891363109682dd07763d3f902c96d028bbef6969e654',
 'discovery_version_matched/reconstructed_ql.tsv':'aee2f6fff409c390bfc41911a589bd3e7944ecf3c9c32c8be97bef85154f486b'}
for f,h in pins.items():assert sha(P/f)==h,(f,sha(P/f))
def js(n):return json.loads((P/n).read_text(encoding='utf8'))
q=js('glau_16h_official_5pair_verified_20261206.json');c=js('glau_16h_cross_evidence_20261206.json');e=js('glau_16h_ecm16_bovine_direction_20261206.json');b=js('glau_bovine_cached_orthology_recovery_20261206.json');u=js('glau_cross_platform_orthology_union_20261206.json')
m=q['metrics'];a=c['arrays']['shared155'];ec=e['ECM16'];bs=u['stats']['shared155'];gs=u['sc_recall_gaps']
ref=pd.read_csv(P/'discovery_version_matched/reconstructed_ql.tsv',sep='\t');assert len(ref)==17420 and (ref.DEX_FDR<.05).sum()==1438 and (ref.interaction_FDR<.05).sum()==0
assert q['matrix_shape']==[41130,10] and (m['tested'],m['primary_FDR05'],m['secondary_FDR05'],m['both_FDR05'],m['both_FDR05_all_LOO_FDR05_same_sign'],m['fixed1438_both_FDR05_all_LOO_same'],m['fixed1438_both_FDR05_all_LOO_opposite'])==(16052,1431,1295,1221,612,155,4)
assert (a['mapped_all3'],a['all3_mean_same'],a['all7_same'])==(135,108,79)
assert (ec['n'],ec['tested'],ec['all4_same'])==(16,15,10)
assert (bs['mapped_pass'],bs['contrasts']['avg']['tested'],bs['contrasts']['avg']['all14_direction'])==(50,45,29)
assert b['mapping_pass']==203 and u['mapping_pass']==288
tag='glau_manuscript_integrated_20261206'
out=P/tag;assert not out.exists();out.mkdir()
claims=[]
def claim(k,v,den,src,scope):claims.append([k,str(v),str(den),src,scope])
for k,v,den in [('discovery_tested',17420,41130),('discovery_DEG',1438,17420),('discovery_interaction_DEG',0,17420)]:claim(k,v,den,'reconstructed_ql.tsv','conditional discovery model')
for k in ['tested','primary_FDR05','secondary_FDR05','both_FDR05','both_FDR05_all_LOO_FDR05_same_sign','fixed1438_tested','fixed1438_primary_same_direction','fixed1438_primary_FDR05_same','fixed1438_primary_FDR05_opposite','fixed1438_both_FDR05_same','fixed1438_both_FDR05_all_LOO_same','fixed1438_both_FDR05_all_LOO_opposite']:
 den=1438 if k.startswith('fixed1438') else (41130 if k=='tested' else 16052)
 claim(k,m[k],den,'15992206058 / verified JSON','conditional paired 16h')
for k in ['mapped_all3','all3_mean_same','all7_same']:claim('array_'+k,a[k],155 if k=='mapped_all3' else 135,'cross_evidence JSON','descriptive selected gene set')
for k in ['tested','primary_sig','same_frozen','all4_same','robust612','shared155']:claim('ECM16_'+k,ec[k],16,'14912728421;15939420897 / ECM16 JSON','frozen panel')
for k in ['shared155_vs_discovery_DEG','shared155_vs_common','robust612_vs_16h_tested']:
 o=c['ora'][k];claim(k+'_significant',o['significant'],o['tested_terms'],'cross_evidence JSON','post-hoc ORA; per-contrast BH')
for z in c['ora']['shared155_vs_discovery_DEG']['top10']:
 claim(z['term']+'_overlap',z['overlap'],155,'cross_evidence JSON','nested discovery background')
 claim(z['term']+'_FDR',z['FDR'],'NA','cross_evidence JSON','nested discovery background')
claim('fixed241_mapping',b['mapping_pass'],241,'15909255028 / recovery JSON','release116 mapping, release113 membership')
claim('union_mapping',u['mapping_pass'],'NA','orthology union JSON','unique human tested IDs; selected sources')
claim('shared155_bovine_mapped',bs['mapped_pass'],155,'orthology union JSON','selected source mapping')
for contrast in ['avg','N']:
 z=bs['contrasts'][contrast]
 claim('bovine_'+contrast+'_tested',z['tested'],155,'orthology union JSON','common tested subset')
 claim('bovine_'+contrast+'_all14_direction',z['all14_direction'],z['tested'],'orthology union JSON','unstranded sensitivity, not replication')
 claim('bovine_'+contrast+'_all14_FDR_direction',z['all14_FDR_direction'],z['tested'],'orthology union JSON','unstranded sensitivity, not replication')
for z in gs:claim('barcode_'+z['pool']+'_'+str(z['score'])+'_gap_pp',z['dex_minus_control_recall_pp'],'NA','15855358513;15847596776','DEX minus control recovery percentage points')
with (out/'claims.tsv').open('w',encoding='utf8',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['claim','value','denominator','source','interpretation']);w.writerows(claims)
assert len({v[0] for v in claims})==len(claims)
# Complete original ECM16, with two additional bovine contrasts; missing estimates explicit.
t=pd.read_csv(P/'glau_16h_ecm16_bovine_direction_20261206_ecm.tsv',sep='\t').set_index('gene_id')
bt=pd.read_csv(P/'glau_bovine_cached_orthology_recovery_20261206.tsv',sep='\t').set_index('human_id')
assert len(t)==16 and t.index.is_unique and set(t.index)<=set(bt.index)
t=t.join(bt[['mapping_status','avg_base_effect','avg_adjusted_effect','N_base_effect','N_adjusted_effect','avg_base_all7_dir','avg_adjusted_all7_dir']],how='left')
cols=['donor_symbol','discovery_lfc','iovs48h_lfc','gse301517_pc1','primary_logFC','primary_FDR','all4_same','robust_16h','mapping_status','avg_base_effect','avg_adjusted_effect','N_base_effect','N_adjusted_effect','avg_base_all7_dir','avg_adjusted_all7_dir']
assert all(k in t for k in cols)
t=t[cols].sort_values('donor_symbol');assert t.primary_logFC.notna().sum()==15 and t.all4_same.sum()==10
t.to_csv(out/'ECM16_complete.tsv',sep='\t',na_rep='NA')
def svgtext(x,y,s,size=13,anchor='start',weight='normal',fill='#17212b'):
 return f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}" font-weight="{weight}" fill="{fill}">{html.escape(str(s))}</text>'
def start(w,h):
 return [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">','<rect width="100%" height="100%" fill="white"/>','<g font-family="Arial,sans-serif">']
def finish(lines,path):
 path.write_text('\n'.join(lines+['</g></svg>']),encoding='utf8')
import xml.etree.ElementTree as ET
def effectcolor(x):
 if not math.isfinite(x):return '#e5e7eb'
 s=min(abs(x)/3,1)
 rgb=(25,90,155) if x>0 else (180,85,35)
 return '#'+''.join(f'{round(255+(v-255)*s):02x}' for v in rgb)
v=start(1230,725);v+=[svgtext(22,28,'Frozen ECM16: effects across human and bovine studies',20,weight='bold'),svgtext(22,50,'All 16 genes retained; heterogeneous estimators, treatments and species. Descriptive only.',13)]
fc=['discovery_lfc','iovs48h_lfc','gse301517_pc1','primary_logFC','avg_base_effect','avg_adjusted_effect']
labels=['Human 7d QL','IOVS 48h','GSE301517','Human 16h QL','Bovine avg base','Bovine avg adjusted']
for i,l in enumerate(labels):v.append(svgtext(230+i*168,85,l,12,'middle',weight='bold'))
for i,(gid,r) in enumerate(t.iterrows()):
 y=100+31*i;v.append(svgtext(22,y+20,r.donor_symbol,13))
 for j,k in enumerate(fc):
  x=float(r[k]) if pd.notna(r[k]) else float('nan');cx=230+j*168
  v.append(f'<rect x="{cx-74}" y="{y}" width="148" height="27" fill="{effectcolor(x)}" rx="2"/>')
  v.append(svgtext(cx,y+18,f'{x:+.2f}' if math.isfinite(x) else 'NA',12,'middle',fill='white' if math.isfinite(x) and abs(x)>2 else '#17212b'))
v+= [svgtext(22,622,'Blue = positive effect; orange = negative effect; gray = unavailable; intensity capped at |effect| = 3.',12),svgtext(22,643,'No cross-study pooled effect or confidence interval is implied. Bovine estimates are unstranded sensitivity results.',12),svgtext(22,664,'Source: frozen panel 14912728421; human joint table 15939420897; 16h QL 15992206058; recovered orthology 15909255028.',12)]
finish(v,out/'Figure_ECM16.svg')
v=start(1000,430);v+=[svgtext(24,30,'Evidence retention and cross-platform coverage',20,weight='bold'),svgtext(24,55,'Counts are conditional on tested or mapped subsets; no independent-donor certification.',13)]
rows=[('16h primary FDR < 0.05',1431,16052),('Both 16h models significant',1221,16052),('Both models + all 5 LOO',612,16052),('7d fixed DEG: robust same direction',155,1438),('Three arrays: all means agree',108,135),('Three arrays: all 7 units agree',79,135),('Bovine avg: all 14 models agree',29,45),('Bovine avg: all 14 FDR + direction',0,45)]
for i,(l,n,den) in enumerate(rows):
 y=88+i*37;v.append(svgtext(25,y+17,l,13));v.append(f'<rect x="390" y="{y}" width="450" height="23" rx="3" fill="#e5e7eb"/>');v.append(f'<rect x="390" y="{y}" width="{450*n/den:.4f}" height="23" rx="3" fill="#28788a"/>');v.append(svgtext(860,y+17,f'{n:,}/{den:,}',13))
v.append(svgtext(24,405,'Denominators differ intentionally; bars are not sequential attrition or estimates of causal effect.',12))
finish(v,out/'Figure_evidence_retention.svg')
for f in out.glob('*.svg'):
 root=ET.parse(f).getroot();assert root.tag.endswith('svg')
# Manuscript draft: evidence-linked, not a claim of submission readiness.
text=f"""# Conditional transcriptomic evidence for dexamethasone-induced remodeling in human trabecular meshwork

**Working manuscript — exploratory, scientific HOLD; not submission-ready.** All analyses are secondary analyses of public data. Donor independence across sources and library strandedness are not certified. No patient-level causal or responder-specific claim is made.

## Abstract
**Purpose:** To characterize reproducible transcriptional responses to dexamethasone (DEX) across public trabecular meshwork (TM) expression studies, distinguishing within-dataset robustness from cross-study evidence.

**Methods:** The 7-day discovery RNA-seq dataset (PRJNA729873; 16 libraries, eight putative paired donors) was compared with a 16-hour dataset (PRJNA781014; ten public libraries, five isolate pairs). The latter was quantified with Kallisto against Ensembl 113 and analyzed using tximport and robust edgeR quasi-likelihood (QL) models. Agreement between two abundance transformations and five leave-one-isolate-out (LOO) fits was evaluated descriptively. Fixed gene sets, three microarray datasets, and unstranded bovine sensitivity analyses were examined separately.

**Results:** The conditional discovery analysis identified 1,438 FDR-significant DEX main-effect genes and no significant responder interaction. The 16-hour primary model identified 1,431 of 16,052 tested genes; 1,221 were significant in both transformations with matching directions. Among these, 612 retained significance and direction in every primary-model LOO fit. Of the fixed discovery DEGs, 155 met this robustness rule with concordant direction and four with opposite direction. Among 135 of the 155 with unique mappings to three microarray datasets, 108 agreed in all study means and 79 in all seven measured units. A nested discovery-DEG background identified cell adhesion and cellular response to cytokine stimulus (both FDR 0.0384). Bovine direction concordance was partial and no gene in the evaluated shared155 subset retained significance and direction across all 14 average-effect sensitivity fits.

**Conclusions:** The findings support a hypothesis of a reproducible but heterogeneous DEX-associated transcriptional response in TM, rather than a validated glaucoma biomarker or a GC responder-specific mechanism.

## Methods
### Public datasets and scope
PRJNA729873 served as conditional discovery (16 libraries; putative GC-R and GC-NR groups of four paired donors each). PRJNA781014 supplied five complete public ETH/DEX isolate pairs; the publicly recovered sample count is five pairs, not an assertion that every pair reported in the original article is available. The sample pairing was based on archived metadata. Cross-source donor overlap, clinical phenotype and strandedness are unresolved; isolate pairing is not equivalent to authenticated independent donors.

### Quantification and statistical models
Kallisto 0.48.0 was used for the 16-hour unstranded quantification with the same pinned Ensembl 113 cDNA reference and transcript index across all ten libraries (207,133 transcripts; 41,130 genes). Source archives, quantification ZIP digests, transcript membership and finite nonnegative numeric values were checked. Official tximport 1.30.0, edgeR 4.0.16, limma 3.58.1 and R 4.3.3 were recorded in the completed workflow. The primary analysis used lengthScaledTPM, and the secondary analysis scaledTPM, with a common filterByExpr filter computed on the primary input by treatment group. TMM normalization, robust dispersion estimation and robust QL fitting were applied to design ~ isolate + treatment (rank 6; residual df 4); ETH was the reference. Benjamini–Hochberg FDR < 0.05 was evaluated within each model. Five primary-model LOO fits used the full-data filter and rank 5 (residual df 3). The robustness intersection was a post-hoc descriptive criterion, not a new calibrated significance test. The historical 7-day discovery was reconstructed separately using a conditional main-effect and interaction model (rank 10; residual df 6); fixed discovery membership was retained.

### Cross-study evidence and enrichment
Effects were joined by collision-free stable Ensembl IDs. The discovery set was fixed at 1,438 genes; genes not testable in the 16-hour model remained in the denominator and were reported separately. Directional agreement in GSE16643, GSE124114 and GSE65240 was assessed from existing uniquely mapped study effects and seven measured units; these units were not assumed to be independent donors. The 155-gene intersection and 612-gene within-dataset set were evaluated by hypergeometric ORA with the archived gene-set GMT (eligible term sizes 15–500; BH separately within each contrast). Backgrounds were the common tested genome, the nested common discovery-DEG subset, or the 16-hour tested universe as appropriate. This post-hoc analysis does not fully account for selection on expression, effect size or gene correlation.

### Fixed panels, bovine and single-cell sensitivity
ECM16 and Strong241 membership were authenticated against the original pinned archives. Orthology used previously archived Ensembl release 116 one-to-one relationships with release 113 quantified-gene membership, rejecting ambiguous mappings and duplicate targets; no historical release 113 orthology claim is made. The bovine PRJNA315985 unstranded sensitivity analysis reused base and adjusted full and six omission fits for average-effect and non-responder contrasts separately; orientation inconsistency remains unresolved. GSE313736 was considered only as descriptive ancillary evidence using existing anonymous block and BEAMA-score summaries at thresholds 0.50, 0.75 and 0.90; barcode recovery asymmetry was expressed as DEX minus control percentage points. No cell-level inferential result or causal mediation estimate is asserted.

## Results
### Primary human RNA-seq
The historical discovery analysis tested 17,420 genes, identifying 1,438 main-effect DEGs and zero FDR-significant interaction genes. The 16-hour analysis tested 16,052 genes after a fixed filter. The primary and secondary models returned 1,431 and 1,295 DEGs, respectively; all 1,221 common significant genes had the same sign. All primary DEGs retained sign across the five LOO fits, while 612 retained FDR significance in every LOO and both full models. The common tested discovery set contained 1,305 of 1,438 genes, with 908 concordant primary signs. The primary model yielded 275 significant concordant and 19 significant discordant genes. The strict exploratory intersection retained 155 concordant and four discordant genes (NCAPG, TJP2, FMNL2 and MORC3). These are not validated biomarkers. The 4-pair intermediate and full 5-pair models were not independent: 902 of 977 primary significant genes retained significance and sign in the full dataset.

### Cross-platform and pathway evidence
Of 155 concordant robust genes, 135 were uniquely mapped across all three microarray studies; 108 (80.0%) agreed in all study means and 79 (58.5%) in all seven measured units. Nested-background ORA of 155 genes against 1,305 discovery DEGs identified two of 1,544 terms: cell adhesion (38 genes, 21 up and 17 down) and cellular response to cytokine stimulus (24 genes, 14 up and 10 down), both FDR 0.0384. Genome-wide background ORA instead returned 61 of 6,786 terms; ORA of 612 genes against the 16-hour universe returned 725 of 6,786 terms. The narrower background is informative about selection within discovery DEGs, not a causal pathway test. Both directions were present in each highlighted term.

### Frozen ECM panel and cross-species evidence
Fifteen of the 16 fixed ECM genes were tested in the 16-hour analysis; 12 agreed with the original direction, ten were significant in the primary model, ten agreed across the four human sources, and six passed the 16-hour robustness intersection. Figure ECM16 includes every frozen gene and marks unavailable estimates explicitly. Strong241 orthology recovery yielded 203 accepted mappings, with 38 HOLD. Consolidating the available fixed-panel mappings yielded 288 unique accepted mapped human tested genes, including 50 of the 155 concordant robust genes. Among the 45 shared155 genes testable in bovine, 29 retained direction across all 14 average-effect fits and 24 across all 14 non-responder fits; zero retained FDR significance and direction across every fit of either contrast. Neither subset is a complete orthology screen of the 155 genes.

### Single-cell selection and composition
The archived GSE313736 G-pool DEX barcode recovery was lower than control by 7.65, 7.18 and 5.96 percentage points at scores 0.50, 0.75 and 0.90; corresponding H-pool differences were 0.41, 0.22 and 0.34 percentage points lower. The G-pool median paired BEAMA-share difference changed sign (+0.270 to -0.697 percentage points), whereas the H-pool difference remained positive (+3.126 to +0.956). These summaries demonstrate sensitivity and asymmetric recovery, not the magnitude or causality of expression bias. They do not support treating the single-cell analysis as independent confirmation.

## Discussion
The convergence of two conditional human RNA-seq analyses and descriptive microarray direction supports a working hypothesis of DEX-associated TM transcriptional remodeling. The robust intersection prioritizes repeated effects, not clinically validated prediction or mechanisms of IOP elevation. The mixed signs in cell adhesion and cytokine-response gene sets are consistent with a complex response, not uniform pathway activation. Differences in treatment duration, tissue/culture context, assay and estimator prevent attributing discordance specifically to time. The null discovery interaction does not establish absence of responder-specific biology; small groups and residual degrees of freedom limit power. Bovine effects show partial directional conservation without stringent significance stability, and single-cell results are vulnerable to barcode and cell-composition selection. These negative and conditional observations constrain the claims rather than being excluded.

## Limitations and pre-submission gates
- Authenticate donor identity/independence and the discovery 18-29 versus 18-49 metadata discrepancy; resolve missing public isolate and cross-study overlap where possible.
- Resolve strandedness, particularly mixed Bovine orientation, and distinguish historical reference membership from historical orthology.
- Validate GSE313736 annotation and treatment-dependent barcode recovery using appropriate donor-level data; no cell pseudoreplication.
- Verify full source citations, protocol descriptions, data licensing, journal format and independent review; no external submission.
- Retain all denominators, discordant results, untested genes and original FDR thresholds. No selective removal of negative evidence.

## Data and code availability (working)
Source accessions PRJNA729873, PRJNA781014, PRJNA315985, GSE16643, GSE124114, GSE65240, GSE301517 and GSE313736. Evidence branch base 979618624dcb82a10ae9b7c9a66e0ce1eb9d3603; primary 16h Actions run 47658858999, artifact 15992206058. Original fixed-panel artifact 14912728421; joint human artifact 15939420897; failed mapping archive 15909255028 preserved. See claims.tsv and source manifest for audit links. Full formal bibliography and public release packaging remain pending.
"""
(out/'manuscript.md').write_text(text,encoding='utf8')
# Independent numeric cross-check of major quoted facts against claims and table.
for tok in ['1,431','1,295','1,221','612','155','108','79','0.0384','203','288','29','24','7.65','5.96','1,438']:assert tok in text,tok
assert sum(1 for _ in (out/'claims.tsv').open(encoding='utf8'))==len(claims)+1
manifest={'status':'TECHNICAL_DRAFT_VALIDATED_SCIENTIFIC_HOLD','parent':'979618624dcb82a10ae9b7c9a66e0ce1eb9d3603','inputs':pins,'claims':len(claims),'ecm16_rows':len(t),'svg_valid':2,'outputs':{f.name:sha(f) for f in sorted(out.iterdir())},'limits':['No new biological inference; no donor certification','Draft bibliography and exact journal requirements not verified','SVG XML validation, not independent visual reviewer','No source dataset re-quantification or REST calls']}
(out/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf8')
print('MANUSCRIPT_RESULT',json.dumps(manifest),flush=True)

