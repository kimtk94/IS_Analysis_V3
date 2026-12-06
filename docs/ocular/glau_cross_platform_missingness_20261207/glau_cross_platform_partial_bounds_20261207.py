from pathlib import Path
import csv,json,hashlib,zipfile,base64
p=Path(__file__).parent
src=p/"glau_effect_magnitude_cross_platform_20261207"/"gene_evidence.tsv"
rows=list(csv.DictReader(src.open(encoding="utf-8-sig"),delimiter="\t"))
s=[r for r in rows if r["direction_class"]=="same"]
assert len(s)==155
def f(r,k):return r[k]=="True"
def sharp(g):
 a=sum(f(r,"array_eligible") and f(r,"bovine_tested") and f(r,"array_all7_units_same") and f(r,"both_contrasts_all14_dir") for r in g)
 d=sum((f(r,"array_eligible") and not f(r,"array_all7_units_same")) or (f(r,"bovine_tested") and not f(r,"both_contrasts_all14_dir")) for r in g)
 return {"n":len(g),"known_success":a,"known_failure":d,"unresolved":len(g)-a-d,"lower":a/len(g),"upper":(len(g)-d)/len(g)}
dest=p/"glau_cross_platform_missingness_20261207.json"
out=json.loads(dest.read_text())
groups={"same155":s,"up":[r for r in s if float(r["primary_logFC"])>0],"down":[r for r in s if float(r["primary_logFC"])<0],"ECM16_overlap":[r for r in s if f(r,"ECM16")],"adhesion":[r for r in s if f(r,"GO:0007155")],"cytokine":[r for r in s if f(r,"GO:0071345")],"opposite4":[r for r in rows if r["direction_class"]!="same"]}
out["joint_partial_information_bounds"]={k:sharp(g) for k,g in groups.items()}
out["reference_update"]={"GSE301517":{"PMID":"41890121","source":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301517","scope":"21 arrays/libraries, 14 control/DEX libraries across TM62, TM70, TM72; 7 resource libraries excluded. Bibliographic linkage via GEO; publication version not authenticated."},"GSE313736":{"source":"https://ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9373278","scope":"GEO supplies demuxlet assignments and separate barcodes; donor-aware analysis feasible in principle but barcode and donor assignment QC not performed."}}
dest.write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
assert json.loads(dest.read_text())==out
z=p/"glau_cross_platform_missingness_20261207.zip"
with zipfile.ZipFile(z,"w",zipfile.ZIP_DEFLATED) as f:
 for x in [dest,p/"glau_cross_platform_missingness_20261207.py",Path(__file__)]:f.write(x,x.name)
with zipfile.ZipFile(z) as f:assert f.testzip() is None
print("SHARP",json.dumps(out["joint_partial_information_bounds"]),flush=True)
print("ZIP",hashlib.sha256(z.read_bytes()).hexdigest(),flush=True)
# Use existing reviewed publisher helper only; no main or other branch changes.
helper=(p/"publish_glau_provenance_and_threshold_20261207.py").read_text(encoding="utf-8-sig").split("folder=P/")[0]
exec(helper)
branch="research/glau-manuscript-evidence-20261206"
head=api(repo+"/git/ref/heads/"+branch)["object"]["sha"]
source_path="docs/ocular/glau_effect_magnitude_cross_platform_20261207/gene_evidence.tsv"
raw=api(repo+"/contents/"+source_path+"?ref="+head)
assert digest(base64.b64decode(raw["content"]))==out["source_sha256"],"Source Git hash mismatch"
files={"docs/ocular/glau_cross_platform_missingness_20261207/"+x.name:x.read_bytes() for x in [dest,p/"glau_cross_platform_missingness_20261207.py",Path(__file__)]}
commit=commit_files(branch,head,files,"Glaucoma: quantify missingness-aware cross-platform support without changing fixed panels")
print("GIT",json.dumps({"branch":branch,"commit":commit,"readback":"PASS","sha256":{k:digest(v) for k,v in files.items()}}),flush=True)
