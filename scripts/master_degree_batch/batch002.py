"""Batch 002: bounded public sources and aggregate outputs only."""
import csv,gzip,hashlib,json,math,re,statistics,subprocess,sys,urllib.request
from collections import Counter,defaultdict
from pathlib import Path
ROOT=Path(__file__).resolve().parent
OUT=Path("results/result.json")
TMP=Path("work")
class Hold(Exception):pass
def require(ok,msg):
    if not ok:raise Hold(msg)
def save(obj):
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n",encoding="utf-8")
def fetch(acc,folder,name,cap,expected=None):
    url=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/{folder}/{name}"
    path=TMP/name;h=hashlib.sha256();n=0
    req=urllib.request.Request(url,headers={"User-Agent":"PublicResearchBatch/2.0"})
    with urllib.request.urlopen(req,timeout=90) as r,open(path,"wb") as f:
        require(r.geturl().startswith("https://ftp.ncbi.nlm.nih.gov/geo/"),"unreviewed redirect")
        size=r.headers.get("Content-Length")
        require(not size or int(size)<=cap,"declared input exceeds byte limit")
        while True:
            b=r.read(1024*1024)
            if not b:break
            n+=len(b);require(n<=cap,"byte limit");h.update(b);f.write(b)
    require(n>0 and (not expected or h.hexdigest()==expected),"source hash mismatch")
    return path,{"url":url,"bytes":n,"sha256":h.hexdigest()}
def header(f):
    fields=defaultdict(list)
    for l in f:
        if l.startswith("!series_matrix_table_begin"):return fields
        if l.startswith("!Sample_"):
            r=next(csv.reader([l],delimiter="\t"));fields[r[0]].append(r[1:])
    raise Hold("matrix table boundary absent")
def attr(fields,key,n):
    v=[r for r in fields["!Sample_characteristics_ch1"] if len(r)==n and all(x.startswith(key+": ") for x in r)]
    require(len(v)==1,"author field missing or ambiguous: "+key)
    return [x[len(key)+2:] for x in v[0]]
def one(fields,key,n):
    x=fields[key];require(len(x)==1 and len(x[0])==n,"invalid "+key);return x[0]
def triples(titles,ids,participants,condition,description):
    require(len(titles)==81 and len(set(titles))==81 and len(set(ids))==81,"81 unique samples required")
    require(all(re.fullmatch(r"GSM\d+",x) for x in ids),"GSM identity")
    rows=[]
    for t,p,c,d in zip(titles,participants,condition,description):
        m=re.fullmatch(r"(A|BD|BE)(\d+)",t)
        require(m and m[2]==p and c in ("Baseline","1set","4set") and d==t+"_"+c,"author identity mismatch")
        require((m[1]=="A")==(c=="Baseline"),"baseline mismatch")
        rows.append((m[1]+"_"+p,p,c))
    require(len({x[1] for x in rows})==27,"27 participants")
    require(all(Counter(x[2] for x in rows if x[1]==p)==Counter({"Baseline":1,"1set":1,"4set":1}) for p in set(participants)),"incomplete triplets")
    return rows
def holm(p):
    order=sorted(range(len(p)),key=lambda i:p[i]);out=[0.]*len(p);m=0.
    for k,i in enumerate(order):
        m=max(m,min(1.,(len(p)-k)*p[i]));out[i]=m
    return out
def model(task,p,m,sources,**extra):
    save({"task":task,"status":"input_validated","scientific_status":"HOLD","sources":sources,**extra})
    subprocess.run(["Rscript",str(ROOT/"batch002_counts.R"),task,str(p),str(m)],check=True)
def muscle():
    a="GSE277819"
    m,ms=fetch(a,"matrix",a+"_series_matrix.txt.gz",8*1024**2,"12ddfca1171d9fde5fd5f07219a9a6dfed8b16771b9ba677474451527dee6eb3")
    p,ps=fetch(a,"suppl",a+"_raw_counts.txt.gz",16*1024**2,"7b928762b2b5eeafc19729168df5ae5b041ea974f5634e0b430eef1f59ea4007")
    with gzip.open(m,"rt",encoding="utf-8") as f:fields=header(f)
    rows=triples(one(fields,"!Sample_title",81),one(fields,"!Sample_geo_accession",81),attr(fields,"participant id",81),attr(fields,"condition",81),one(fields,"!Sample_description",81))
    with gzip.open(p,"rt",encoding="utf-8") as f:hdr=next(csv.reader(f,delimiter="\t"))
    require(len(hdr)==81 and set(hdr)=={x[0] for x in rows},"count header mismatch")
    m=TMP/"muscle_meta.tsv"
    with m.open("w",newline="") as f:
        w=csv.writer(f,delimiter="\t");w.writerow(["sample","donor","condition"]);w.writerows(rows)
    model("muscle",p,m,[ms,ps],samples=81,participants=27)
def ckd():
    a="GSE183276";b=a+"_Kidney_Healthy-Injury_Cell_Atlas_scCv3_"
    m,ms=fetch(a,"suppl",b+"Metadata_03282022.txt.gz",20*1024**2,"7f90d8d00b0ebe4b52bcb01d1d87b0f291777706d4ef166f8903bf430b9592fe")
    save({"task":"ckd","status":"metadata_verified","scientific_status":"HOLD","sources":[ms]})
    p,ps=fetch(a,"suppl",b+"Counts_03282022.RDS.gz",1800*1024**2)
    model("ckd",p,m,[ms,ps])
def oral():
    a="GSE176221"
    m,ms=fetch(a,"soft",a+"_family.soft.gz",1024**2,"e83ff9bedc28816d25dc770a62f10048436f36a79493ff3cddfdac6236994362")
    p,ps=fetch(a,"suppl",a+"_genes_fpkm_expression.txt.gz",20*1024**2,"1685eaa28757460eddf43564fdccb2eddfb056a123907bd5764a7a311d6b7468")
    rows=[]
    with gzip.open(m,"rt",encoding="utf-8") as f:
        for l in f:
            if l.startswith("^SAMPLE = "):rows.append({"gsm":l.split(" = ",1)[1].strip()})
            elif rows and l.startswith("!Sample_title = "):rows[-1]["title"]=l.split(" = ",1)[1].strip()
    require(len(rows)==9 and len({r["gsm"] for r in rows})==9,"9 unique samples")
    mapped=[]
    for r in rows:
        q=re.fullmatch(r"Tumor\s*(\d+)\s*_?\s*\(LNM([+-])\)",r.get("title",""))
        require(q,"unrecognized author title")
        mapped.append(("count.Tumor_"+q[1],"LNMplus" if q[2]=="+" else "LNMminus"))
    require(len(set(x[0] for x in mapped))==9 and Counter(x[1] for x in mapped)==Counter({"LNMplus":5,"LNMminus":4}),"group mismatch")
    m=TMP/"oral_meta.tsv"
    with m.open("w",newline="") as f:
        w=csv.writer(f,delimiter="\t");w.writerow(["sample","condition"]);w.writerows(mapped)
    model("oral",p,m,[ms,ps],samples=9)
def ocular():
    a="GSE301517"
    p,ps=fetch(a,"suppl",a+"_Control_vs_Dex_Gene_CPM_MSTR.tsv.gz",12*1024**2,"717f4c9861de4d6b169439ef56a781f50d93ec918c456a9d0e61873e4a6e5f09")
    panel=json.loads((ROOT/"batch002_fixed.json").read_text())["ocular"]
    require(len(panel)==13 and len({x["gene_id"] for x in panel})==13,"frozen fixed13")
    cols={s:{c:[f"{s}_{c}_{k}" for k in range(1,n+1)] for c in ("Control","Dex")} for s,n in [("TM62",4),("TM70",2),("TM72",1)]}
    allcols={x for v in cols.values() for cs in v.values() for x in cs};found={};nrows=0
    with gzip.open(p,"rt",encoding="utf-8") as f:
        r=csv.reader(f,delimiter="\t");hdr=next(r)
        require(len(hdr)==24 and len(set(hdr))==24 and set(hdr[10:])==allcols,"CPM column contract")
        wanted={g["gene_id"] for g in panel}
        for row in r:
            require(len(row)==24,"invalid matrix width");nrows+=1
            if row[0] in wanted:
                require(row[0] not in found,"duplicate gene")
                v={c:float(row[hdr.index(c)]) for c in allcols}
                require(all(math.isfinite(x) and x>=0 for x in v.values()),"invalid CPM");found[row[0]]=v
    require(len(found)==13,"fixed13 incomplete")
    out=[]
    for g in panel:
        v=found[g["gene_id"]];sg=int(g["expected_sign"]);sc=[]
        for pc in (.1,1.,2.):
            d=[math.log2((statistics.mean(v[c] for c in arms["Dex"])+pc)/(statistics.mean(v[c] for c in arms["Control"])+pc)) for arms in cols.values()]
            loo=[statistics.mean(d[:i]+d[i+1:]) for i in range(3)]
            sc.append({"pseudocount":pc,"equal_strain_mean":statistics.mean(d),"matching_strains":sum(x*sg>0 for x in d),"loo_range":[min(loo),max(loo)],"all_loo_match":all(x*sg>0 for x in loo)})
        out.append({**g,"scenarios":sc,"stable_across_all":all(s["all_loo_match"] and s["equal_strain_mean"]*sg>0 for s in sc)})
    save({"task":"ocular","status":"descriptive_analysis_complete","scientific_status":"HOLD","source":ps,"matrix_rows":nrows,"named_strains":3,"technical_profiles":14,"stable_genes":sum(x["stable_across_all"] for x in out),"fixed_genes":13,"results":out,"limits":"Selected panel from prior evidence, not independent replication; three named strains, not certified donors; no gene p-values or causal time/dose claim."})
def hcc():
    from scipy import stats
    a="GSE76297"
    p,ps=fetch(a,"matrix",a+"_series_matrix.txt.gz",100*1024**2,"e448ab8003e707e75f90b0922374f500c95e1b900d5ad6e70e6ecbd9d9ad9045")
    probes={"TC08000729.hg.1":"SQLE","TC17001406.hg.1":"ACACA","TC17002601.hg.1":"ACACA"}
    with gzip.open(p,"rt",encoding="utf-8") as f:
        fields=header(f);ids=one(fields,"!Sample_geo_accession",304);disease=attr(fields,"disease state",304);tissue=attr(fields,"tissue",304);donor=attr(fields,"individual",304)
        require(len(set(ids))==304,"duplicate GSM")
        hc="Hepatocellular carcinoma (HCC)";cc="Cholangiocarcinoma (CCA)";tu="Liver Tumor Tissue";nt="Liver Non-Tumor Tissue"
        require(set(disease)=={hc,cc} and set(tissue)=={tu,nt},"unreviewed disease/tissue")
        pairs=defaultdict(list)
        for i,(d,k,t) in enumerate(zip(donor,disease,tissue)):
            require(d and k and t,"missing author donor");pairs[d].append((k,t,i))
        cohorts={hc:[],cc:[]}
        for rows in pairs.values():
            if len(rows)==2 and rows[0][0]==rows[1][0] and {x[1] for x in rows}=={tu,nt}:
                by={x[1]:x[2] for x in rows};cohorts[rows[0][0]].append((by[tu],by[nt]))
        require([len(cohorts[hc]),len(cohorts[cc])]==[58,91],"frozen pairing mismatch")
        r=csv.reader(f,delimiter="\t");hdr=next(r)
        require(hdr[0]=="ID_REF" and hdr[1:]==ids,"exact header/order mismatch")
        found={};end=False
        for row in r:
            if row and row[0]=="!series_matrix_table_end":end=True;break
            require(len(row)==305,"matrix width")
            if row[0] in probes:
                require(row[0] not in found,"duplicate probe");v=list(map(float,row[1:]));require(all(math.isfinite(x) for x in v),"nonfinite expression");found[row[0]]=v
        require(end and set(found)==set(probes),"incomplete probe matrix")
    def desc(x):
        se=statistics.stdev(x)/math.sqrt(len(x));t=float(stats.t.ppf(.975,len(x)-1));m=statistics.mean(x)
        return {"n_pairs":len(x),"mean_delta":m,"ci95":[m-t*se,m+t*se],"positive":sum(y>0 for y in x)}
    out=[]
    for probe,gene in probes.items():
        v=found[probe];x=[v[i]-v[j] for i,j in cohorts[hc]];y=[v[i]-v[j] for i,j in cohorts[cc]]
        t=stats.ttest_ind(x,y,equal_var=False);ci=t.confidence_interval()
        out.append({"gene":gene,"probe":probe,"hcc":desc(x),"cca":desc(y),"difference_of_mean_deltas":statistics.mean(x)-statistics.mean(y),"welch_ci95":[float(ci.low),float(ci.high)],"p":float(t.pvalue)})
    for x,padj in zip(out,holm([x["p"] for x in out])):x["holm_three"]=padj
    save({"task":"hcc","status":"specificity_analysis_complete","scientific_status":"HOLD","source":ps,"hcc_pairs":58,"cca_pairs":91,"results":out,"limits":"Same TIGER-LC HCC cohort as PR620; new CCA comparator. Exploratory unadjusted contrast; no diagnostic specificity, causal or independent HCC claim."})
def main():
    task=sys.argv[1];TMP.mkdir(exist_ok=True);save({"task":task,"status":"started","scientific_status":"HOLD"})
    try:{"muscle":muscle,"ckd":ckd,"oral":oral,"ocular":ocular,"hcc":hcc}[task]()
    except Hold as e:
        old=json.loads(OUT.read_text());save({**old,"status":"blocked","scientific_status":"HOLD","reason":str(e)})
    except Exception as e:
        old=json.loads(OUT.read_text());save({**old,"status":"failed","scientific_status":"HOLD","reason":type(e).__name__+": "+str(e)[:300]});raise
if __name__=="__main__":main()

