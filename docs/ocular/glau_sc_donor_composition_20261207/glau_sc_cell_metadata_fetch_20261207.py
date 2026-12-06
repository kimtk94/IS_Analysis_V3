from pathlib import Path
import urllib.request,gzip,hashlib,concurrent.futures
p=Path(__file__).parent
def fetch(name):
 url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE313nnn/GSE313736/suppl/"+name
 f=p/name
 if not f.exists():
  with urllib.request.urlopen(url,timeout=40) as r:
   n=int(r.headers.get("Content-Length") or 0)
   print(name,"HTTP",r.status,"bytes",n,flush=True)
   if n>150_000_000:raise ValueError("size cap")
   t=f.with_suffix(".part")
   with t.open("wb") as o:
    while True:
     chunk=r.read(1024*1024)
     if not chunk:break
     o.write(chunk)
     if o.tell()>150_000_000:raise ValueError("size cap")
   with gzip.open(t,"rb") as q:
    while q.read(1024*1024):pass
   t.rename(f)
 with gzip.open(f,"rt",encoding="utf-8-sig") as q:
  print(name,"HEADER",q.readline().strip(),flush=True)
 print(name,"SIZE",f.stat().st_size,"SHA256",hashlib.sha256(f.read_bytes()).hexdigest(),flush=True)
names=["GSE313736_HTMC_scRNA_cell_metadata.tsv.gz","GSE313736_HTMC_scRNA_donor_metadata.tsv.gz"]
with concurrent.futures.ThreadPoolExecutor(2) as ex:
 for n,r in zip(names,ex.map(fetch,names)):pass
