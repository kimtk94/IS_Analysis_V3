"""Targeted CKD retry: decode the verified double-gzip public RDS once."""
import gzip,hashlib,json,subprocess
from pathlib import Path
import batch002 as b
def main():
    b.TMP.mkdir(exist_ok=True)
    b.save({"task":"ckd","status":"started","scientific_status":"HOLD","parent_run":47810406201})
    try:
        a="GSE183276";prefix=a+"_Kidney_Healthy-Injury_Cell_Atlas_scCv3_"
        m,ms=b.fetch(a,"suppl",prefix+"Metadata_03282022.txt.gz",20*1024**2,"7f90d8d00b0ebe4b52bcb01d1d87b0f291777706d4ef166f8903bf430b9592fe")
        p,ps=b.fetch(a,"suppl",prefix+"Counts_03282022.RDS.gz",1800*1024**2,"48ddeaff9f9d836d0f519026e99521868c67b2484de2e335ccac1a1f293ed8ca")
        b.save({"task":"ckd","status":"downloaded","scientific_status":"HOLD","sources":[ms,ps],"parent_run":47810406201})
        inner=b.TMP/"counts_inner.rds.gz"
        h=hashlib.sha256();n=0
        with gzip.open(p,"rb") as r,inner.open("wb") as f:
            while True:
                x=r.read(4*1024**2)
                if not x:break
                n+=len(x);b.require(n<=2200*1024**2,"inner gzip exceeds bound")
                h.update(x);f.write(x)
        with inner.open("rb") as f:b.require(f.read(2)==b"\x1f\x8b","expected inner gzip")
        with gzip.open(inner,"rb") as f:b.require(f.read(2) in (b"X\n",b"A\n",b"B\n"),"inner serialization header not R")
        p.unlink()
        b.save({"task":"ckd","status":"input_validated","scientific_status":"HOLD","sources":[ms,ps],"compression_layers":2,"inner_bytes":n,"inner_sha256":h.hexdigest(),"parent_run":47810406201})
        subprocess.run(["Rscript",str(Path(__file__).resolve().parent/"batch002_counts.R"),"ckd",str(inner),str(m)],check=True)
    except b.Hold as e:
        old=json.loads(b.OUT.read_text());b.save({**old,"status":"blocked","reason":str(e)})
    except Exception as e:
        old=json.loads(b.OUT.read_text());b.save({**old,"status":"failed","reason":type(e).__name__+": "+str(e)[:300]});raise
if __name__=="__main__":main()

