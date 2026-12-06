from pathlib import Path
import csv,gzip,json,collections as C,hashlib,statistics as S,zipfile
p=Path(__file__).parent; root=p/"sc313736_matrix"
gate=json.loads((root/"barcode_gate.json").read_text()); diag=json.loads((root/"barcode_missingness.json").read_text())
bars={x["library"]:set(gzip.decompress((root/(x["stem"]+"_barcodes.tsv.gz")).read_bytes()).decode().splitlines()) for x in gate["libraries"]}
ft=gzip.decompress((root/(gate["libraries"][0]["stem"]+"_features.tsv.gz")).read_bytes()).decode().splitlines()
ids=[x.split("\t")[0].split(".")[0] for x in ft]; assert len(ids)==len(set(ids))==36601
panel=p/"glau_effect_magnitude_cross_platform_20261207"/"gene_evidence.tsv"
r=list(csv.DictReader(panel.open(encoding="utf-8-sig"),delimiter="\t")); assert len(r)==159
groups={"same155":{x["gene_id"] for x in r if x["direction_class"]=="same"},"opposite4":{x["gene_id"] for x in r if x["direction_class"]!="same"}}
assert len(groups["same155"])==155 and len(groups["opposite4"])==4
coverage={k:{"n":len(g),"available":len(g&set(ids)),"missing":len(g-set(ids))} for k,g in groups.items()}
targets={"TM_Fibro":("scpred_vanzyl2022",{"TM_Fibro"}),"Uveal_Fibro":("scpred_vanzyl2022",{"Uveal_Fibro"}),"Beam_JCT":("celltypist_chen2025_fine",{"BeamA","BeamB","JCT"}),"JCT":("celltypist_chen2025_fine",{"JCT"})}
tot=C.Counter(); cells=C.Counter(); donors=set()
with gzip.open(p/"GSE313736_HTMC_scRNA_cell_metadata.tsv.gz","rt",encoding="utf-8-sig") as f:
 for x in csv.DictReader(f,delimiter="\t"):
  s=x["sampleid"]; t=x["DEX Treatment"]; donors.add(s); matched=x["barcode"] in bars[x["library_id"]]
  for scope in (["all","matched"] if matched else ["all"]):
   tot[s,t,scope]+=1
   for k,(field,labels) in targets.items():cells[s,t,scope,k]+=x[field] in labels
assert len(donors)==59
comp={}
for k in targets:
 vals={scope:[100*(cells[s,"dex",scope,k]/tot[s,"dex",scope]-cells[s,"no-dex",scope,k]/tot[s,"no-dex",scope]) for s in sorted(donors)] for scope in ["all","matched"]}
 d=[b-a for a,b in zip(vals["all"],vals["matched"])]
 comp[k]={"all_median_delta_pp":S.median(vals["all"]),"matched_median_delta_pp":S.median(vals["matched"]),"median_abs_donor_change_pp":S.median(abs(x) for x in d),"max_abs_donor_change_pp":max(abs(x) for x in d),"direction_flips":sum(a*b<0 for a,b in zip(vals["all"],vals["matched"]))}
out={"scope":"Feature availability not measured expression; annotation composition sensitivity only. Full barcode gate remains FAIL; no count matrix DE or donor identity reauthentication.","fixed_panel_feature_coverage":coverage,"panel_sha256":hashlib.sha256(panel.read_bytes()).hexdigest(),"composition_missingness_sensitivity":comp,"matrix_gate":"HOLD_FULL_LINKAGE","metadata_retained":diag["exact_match"],"metadata_total":diag["metadata_cells"]}
dest=root/"barcode_feature_sensitivity.json";dest.write_text(json.dumps(out,indent=2)+"\n");assert json.loads(dest.read_text())==out
print("SENSITIVITY",json.dumps(out),flush=True)
z=root/"barcode_gate_complete_evidence.zip"
sources=[root/"barcode_gate.json",root/"barcode_missingness.json",dest,p/"glau_sc_matrix_gate_20261207.py",p/"glau_sc_barcode_missingness_20261207.py",Path(__file__),p/"GSE313736_filelist.txt"]
with zipfile.ZipFile(z,"w",zipfile.ZIP_DEFLATED) as f:
 for x in sources:f.write(x,x.name)
with zipfile.ZipFile(z) as f:assert f.testzip() is None
print("ZIP",hashlib.sha256(z.read_bytes()).hexdigest(),flush=True)
helper=(p/"publish_glau_provenance_and_threshold_20261207.py").read_text(encoding="utf-8-sig").split("folder=P/")[0]
exec(helper)
branch="research/glau-manuscript-evidence-20261206"
head=api(repo+"/git/ref/heads/"+branch)["object"]["sha"]
files={"docs/ocular/glau_sc_barcode_gate_20261207/"+x.name:x.read_bytes() for x in sources}
commit=commit_files(branch,head,files,"Glaucoma: preserve failed exact barcode gate and quantify linkage missingness and feature coverage")
print("GIT",json.dumps({"branch":branch,"commit":commit,"readback":"PASS","files":len(files),"sha256":{k:digest(v) for k,v in files.items()}}),flush=True)
