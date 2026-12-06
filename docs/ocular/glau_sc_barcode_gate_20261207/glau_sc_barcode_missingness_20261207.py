from pathlib import Path
import json,gzip,csv,hashlib,collections as C,statistics as S,re,zipfile
p=Path(__file__).parent; root=p/"sc313736_matrix"
gate=json.loads((root/"barcode_gate.json").read_text()); libs=gate["libraries"]
hashes={}; order_hashes={}; barcode_sets={}; canonical={}
for x in libs:
 stem=x["stem"]; lib=x["library"]
 raw=gzip.decompress((root/(stem+"_features.tsv.gz")).read_bytes())
 ft=[tuple(y.split("\t")) for y in raw.decode().splitlines()]
 hashes[lib]=hashlib.sha256(raw).hexdigest()
 order_hashes[lib]=hashlib.sha256(json.dumps(ft,separators=(",",":")).encode()).hexdigest()
 bar=gzip.decompress((root/(stem+"_barcodes.tsv.gz")).read_bytes()).decode().splitlines()
 barcode_sets[lib]=set(bar)
 canonical[lib]=C.Counter(y.split("-")[0] for y in bar)
counts=C.defaultdict(lambda:[0,0]); group=C.defaultdict(lambda:[0,0]); pools=C.defaultdict(lambda:[0,0]); sidpool={}; suffix_recover=0; fmt=C.Counter()
with gzip.open(p/"GSE313736_HTMC_scRNA_cell_metadata.tsv.gz","rt",encoding="utf-8-sig") as f:
 for r in csv.DictReader(f,delimiter="\t"):
  lib=r["library_id"]; tr=r["DEX Treatment"]; sid=r["sampleid"]; bc=r["barcode"]; match=bc in barcode_sets[lib]
  m=re.fullmatch(r"HTMC_pool-(dex)?([A-I])_GRCh38",lib); assert m
  sidpool[sid]=m[2]
  for d,k in [(counts,(sid,tr)),(group,(tr,"all")),(group,(tr,"scPred:"+r["scpred_vanzyl2022"])),(group,(tr,"CellTypist:"+r["celltypist_chen2025_fine"])),(pools,(m[2],tr))]:
   d[k][0]+=1; d[k][1]+=match
  if not match:
   suffix_recover+=canonical[lib][bc.split("-")[0]]==1
   fmt[bc.rsplit("-",1)[-1]]+=1
assert sum(v[0] for v in counts.values())==169398 and sum(v[1] for v in counts.values())==166323
def row(v):return {"metadata":v[0],"exact_matched":v[1],"missing":v[0]-v[1],"missing_pct":100*(v[0]-v[1])/v[0]}
def table(d):return {"|".join(k):row(v) for k,v in sorted(d.items())}
sids=set(sidpool); assert len(sids)==59
thresholds={str(t):sum(min(counts[s,"dex"][1],counts[s,"no-dex"][1])>=t for s in sids) for t in (20,50,100,200,500)}
deltas=[row(counts[s,"dex"])["missing_pct"]-row(counts[s,"no-dex"])["missing_pct"] for s in sids]
out={"scope":"Exact barcode linkage diagnostic; no fuzzy matching or imputation. Matrix expression values not downloaded or tested. Feature identity assessed on decompressed content and ordered fields.","initial_gate":"FAIL","metadata_cells":169398,"exact_match":166323,"missing":3075,"matrix_only":350171-166323,"compressed_feature_unique":gate["feature_hashes"],"decompressed_feature_unique":len(set(hashes.values())),"ordered_feature_unique":len(set(order_hashes.values())),"feature_order_sha256":order_hashes,"unmatched_unique_base_barcode_candidates":suffix_recover,"unmatched_suffix_counts":dict(fmt),"treatment_annotation":table(group),"pool_treatment":table(pools),"matched_paired_donors":thresholds,"donor_missingness_delta_pp":{"median":S.median(deltas),"min":min(deltas),"max":max(deltas)},"source_gate_sha256":hashlib.sha256((root/"barcode_gate.json").read_bytes()).hexdigest()}
dest=root/"barcode_missingness.json";dest.write_text(json.dumps(out,indent=2)+"\n")
assert json.loads(dest.read_text())==out
z=root/"barcode_gate_evidence.zip"
with zipfile.ZipFile(z,"w",zipfile.ZIP_DEFLATED) as f:
 for x in [root/"barcode_gate.json",dest,p/"glau_sc_matrix_gate_20261207.py",Path(__file__),p/"GSE313736_filelist.txt"]:f.write(x,x.name)
with zipfile.ZipFile(z) as f:assert f.testzip() is None
print(json.dumps({k:v for k,v in out.items() if k not in ("treatment_annotation","feature_order_sha256","pool_treatment")}),flush=True)
print("TREATMENT",json.dumps({k:v for k,v in out["treatment_annotation"].items() if k.endswith("|all") or k.endswith("TM_Fibro") or k.endswith("BeamA") or k.endswith("JCT")}),flush=True)
print("POOL",json.dumps(out["pool_treatment"]),flush=True)
print("ZIP",hashlib.sha256(z.read_bytes()).hexdigest(),flush=True)
