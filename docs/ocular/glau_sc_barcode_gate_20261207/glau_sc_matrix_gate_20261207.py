from pathlib import Path
import csv,gzip,urllib.request,hashlib,json,concurrent.futures,collections,re,os
p=Path(__file__).parent; root=p/"sc313736_matrix"; root.mkdir(exist_ok=True)
rows=list(csv.reader((p/"GSE313736_filelist.txt").open(),delimiter="\t"))
files={r[1]:int(r[3]) for r in rows if r[0]=="File"}
def digest(f):
 h=hashlib.sha256()
 with f.open("rb") as q:
  for x in iter(lambda:q.read(1048576),b""):h.update(x)
 return h.hexdigest()
def fetch(name):
 f=root/name
 if not f.exists():
  u="https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9373nnn/"+name.split("_")[0]+"/suppl/"+name
  t=f.with_suffix(".part")
  with urllib.request.urlopen(u,timeout=60) as r,t.open("wb") as o:
   assert r.status==200
   for x in iter(lambda:r.read(1048576),b""):
    o.write(x)
    if o.tell()>files[name]:raise ValueError("unexpected length")
  assert t.stat().st_size==files[name]
  t.rename(f)
 assert f.stat().st_size==files[name]
 return f
meta=collections.defaultdict(dict)
with gzip.open(p/"GSE313736_HTMC_scRNA_cell_metadata.tsv.gz","rt",encoding="utf-8-sig") as f:
 for r in csv.DictReader(f,delimiter="\t"):
  k=r["library_id"]; bc=r["barcode"]; assert bc not in meta[k]
  meta[k][bc]=(r["sampleid"],r["scpred_vanzyl2022"],r["celltypist_chen2025_fine"])
def gate(stem):
 bc=fetch(stem+"_barcodes.tsv.gz"); ft=fetch(stem+"_features.tsv.gz")
 with gzip.open(bc,"rt") as f: bar=[x.strip() for x in f]
 with gzip.open(ft,"rt") as f: features=[x.rstrip("\r\n").split("\t") for x in f]
 lib="HTMC_pool-"+stem.split("_pool_")[1]+"_GRCh38"; md=meta[lib]
 assert len(bar)==len(set(bar)) and len(features)==len({x[0] for x in features})
 hit=set(bar)&set(md)
 return dict(stem=stem,library=lib,barcodes=len(bar),features=len(features),feature_types=dict(collections.Counter(x[2] for x in features)),metadata=len(md),matched=len(hit),missing=len(md)-len(hit),matrix_only=len(bar)-len(hit),barcode_sha256=digest(bc),feature_sha256=digest(ft),matrix_expected_bytes=files[stem+"_matrix.mtx.gz"])
stems=sorted(n.removesuffix("_barcodes.tsv.gz") for n in files if n.endswith("_barcodes.tsv.gz"))
with concurrent.futures.ThreadPoolExecutor(4) as ex: result=list(ex.map(gate,stems))
out=dict(scope="Barcode files vs processed singlet metadata; matrix values not yet tested. Matrix-only barcodes are not assigned to donor pseudobulk.",libraries=result,total_metadata=sum(x["metadata"] for x in result),total_matched=sum(x["matched"] for x in result),total_matrix_barcodes=sum(x["barcodes"] for x in result),feature_hashes=len({x["feature_sha256"] for x in result}),matrix_total_bytes=sum(x["matrix_expected_bytes"] for x in result))
assert len(result)==18 and out["total_metadata"]==169398
(root/"barcode_gate.json").write_text(json.dumps(out,indent=2)+"\n")
print("BARCODE_GATE",json.dumps(out),flush=True)
assert out["total_matched"]==169398 and out["feature_hashes"]==1
# Select the smallest total compressed paired pool, no expression outcome used.
pair=min("ABCDEFGHI",key=lambda k:sum(x["matrix_expected_bytes"] for x in result if x["stem"].endswith("_"+k) or x["stem"].endswith("_dex"+k)))
selected=[x for x in result if x["stem"].endswith("_"+pair) or x["stem"].endswith("_dex"+pair)]
assert len(selected)==2
print("PILOT",pair,sum(x["matrix_expected_bytes"] for x in selected),flush=True)
def getmatrix(x):
 f=fetch(x["stem"]+"_matrix.mtx.gz")
 print("MATRIX_FETCH",x["stem"],f.stat().st_size,digest(f),flush=True)
with concurrent.futures.ThreadPoolExecutor(2) as ex:list(ex.map(getmatrix,selected))
