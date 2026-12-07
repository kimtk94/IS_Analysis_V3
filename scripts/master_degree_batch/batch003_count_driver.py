"""Two count-derived work packages; pinned input and aggregate-only output."""
import gzip,hashlib,json,subprocess,sys
from pathlib import Path
import batch002 as b
ROOT=Path(__file__).resolve().parent
def main():
    kind=sys.argv[1];b.TMP.mkdir(exist_ok=True)
    if kind=="muscle_panel":
        a="GSE277819"
        m,ms=b.fetch(a,"matrix",a+"_series_matrix.txt.gz",8*1024**2,"12ddfca1171d9fde5fd5f07219a9a6dfed8b16771b9ba677474451527dee6eb3")
        p,ps=b.fetch(a,"suppl",a+"_raw_counts.txt.gz",16*1024**2,"7b928762b2b5eeafc19729168df5ae5b041ea974f5634e0b430eef1f59ea4007")
        import csv
        with gzip.open(m,"rt",encoding="utf-8") as f:fields=b.header(f)
        rows=b.triples(b.one(fields,"!Sample_title",81),b.one(fields,"!Sample_geo_accession",81),b.attr(fields,"participant id",81),b.attr(fields,"condition",81),b.one(fields,"!Sample_description",81))
        m=b.TMP/"muscle_meta.tsv"
        with m.open("w",newline="") as f:
            w=csv.writer(f,delimiter="\t");w.writerow(["sample","donor","condition"]);w.writerows(rows)
        b.save({"status":"input_validated","sources":[ms,ps]})
    else:
        a="GSE183276";prefix=a+"_Kidney_Healthy-Injury_Cell_Atlas_scCv3_"
        m,ms=b.fetch(a,"suppl",prefix+"Metadata_03282022.txt.gz",20*1024**2,"7f90d8d00b0ebe4b52bcb01d1d87b0f291777706d4ef166f8903bf430b9592fe")
        outer,ps=b.fetch(a,"suppl",prefix+"Counts_03282022.RDS.gz",1800*1024**2,"48ddeaff9f9d836d0f519026e99521868c67b2484de2e335ccac1a1f293ed8ca")
        p=b.TMP/"counts_inner.rds.gz";h=hashlib.sha256();n=0
        with gzip.open(outer,"rb") as f,p.open("wb") as w:
            for x in iter(lambda:f.read(4*1024**2),b""):
                n+=len(x);b.require(n<=2200*1024**2,"inner bound");w.write(x);h.update(x)
        b.require(h.hexdigest()=="eaa88b7342cf8746bef8553cb8f3c22d87bc6f9d1302aa42b9fd87e02685bf7a","inner hash mismatch")
        outer.unlink()
        b.save({"status":"input_validated","sources":[ms,ps],"inner_sha256":h.hexdigest(),"inner_bytes":n})
    subprocess.run(["Rscript",str(ROOT/"batch003_counts.R"),kind,str(p),str(m),str(ROOT/"batch003_panel.json")],check=True)
if __name__=="__main__":
    try:main()
    except b.Hold as e:b.save({"status":"blocked","reason":str(e)})

