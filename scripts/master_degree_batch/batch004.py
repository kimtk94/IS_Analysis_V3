"""Batch004: bounded source recovery, new cohort work, aggregate-only outputs."""
import csv,gzip,hashlib,io,json,math,re,statistics,sys,time,urllib.parse,urllib.request,urllib.error,xml.etree.ElementTree as ET
from collections import Counter,defaultdict
from pathlib import Path
import batch002 as b
import batch003 as p
ROOT=Path(__file__).resolve().parent
OUT=Path("results/result.json")
REG=ROOT/"batch004_registry.json"
class SourceUnavailable(Exception):pass
def check(x,msg):b.require(x,msg)
def digest(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(",",":")).encode()).hexdigest()
def registry():
    r=json.loads(REG.read_text(encoding="utf8")); ids=[t["id"] for t in r]
    check(0<len(r)<=64 and len(ids)==len(set(ids)),"invalid registry size/IDs")
    check(all(re.fullmatch(r"[a-z0-9-]+",t["id"]) and t["kind"] in HANDLERS and t["topic"] in {"hcc","ocular","ckd","oral","muscle","skin","metabolic"} for t in r),"invalid task")
    return r
HOSTS={"ftp.ncbi.nlm.nih.gov","www.ncbi.nlm.nih.gov","eutils.ncbi.nlm.nih.gov","www.ebi.ac.uk","zenodo.org"}
def download(u,cap,expected=None,algo="sha256"):
    check(urllib.parse.urlsplit(u).scheme=="https" and urllib.parse.urlsplit(u).hostname in HOSTS,"unreviewed source")
    for attempt in range(2):
        try:
            with urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"MasterDegreeResearch/4.0","Accept-Encoding":"identity"}),timeout=45) as r:
                check(urllib.parse.urlsplit(r.geturl()).hostname in HOSTS,"redirect")
                n=r.headers.get("Content-Length");check(not n or int(n)<=cap,"download size bound")
                raw=r.read(cap+1)
            check(0<len(raw)<=cap,"download bound")
            if expected:check(hashlib.new(algo,raw).hexdigest()==expected,"source hash mismatch")
            return raw,{"url":u,"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest()}
        except (urllib.error.URLError,TimeoutError,ConnectionError) as e:
            if attempt==1 or isinstance(e,urllib.error.HTTPError) and e.code in (400,401,403,404):raise SourceUnavailable(str(e)) from e
            time.sleep(3)
def eutils(endpoint,**params):
    time.sleep(1.1)
    return download("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"+endpoint+".fcgi?"+urllib.parse.urlencode(params),16*1024**2)
def pubmed_rows(raw,expected=None):
    root=ET.fromstring(raw);records=[]
    for article in root.findall(".//PubmedArticle"):
        med=article.find("MedlineCitation");a=med.find("Article");pmid=med.findtext("PMID")
        if expected is not None:check(pmid in expected,"unexpected PMID")
        title=" ".join("".join(a.find("ArticleTitle").itertext()).split())
        abstract=" ".join(" ".join(x.itertext()) for x in a.findall(".//AbstractText"))
        ids={x.get("IdType"):x.text for x in article.findall(".//ArticleId")}
        terms=[k for k in ("paired","donor","cohort","replication","single-cell","single-nucleus","pseudobulk","proteomics","RNA-seq","validation","longitudinal","randomized","controlled access") if k.lower() in abstract.lower()]
        records.append({"pmid":pmid,"pmcid":ids.get("pmc"),"doi":ids.get("doi"),"title":title,"journal":a.findtext("Journal/Title"),"year":a.findtext("Journal/JournalIssue/PubDate/Year"),"design_terms":terms,"geo_accessions":sorted(set(re.findall(r"\b(?:GSE|GCST|PXD|PRJNA)\d+\b",abstract)))})
    check(len({x["pmid"] for x in records})==len(records),"duplicate PMID")
    return records
def literature(t):
    try:
        raw,src=eutils("esearch",db="pubmed",term=t["source"],retmode="json",retmax=20,sort="relevance")
        d=json.loads(raw)["esearchresult"];ids=d["idlist"]
        if ids:
            a,s=eutils("efetch",db="pubmed",id=",".join(ids),retmode="xml")
            records=pubmed_rows(a,set(ids));check(len(records)==len(ids),"incomplete PubMed fetch")
        else:records=[];s=None
        return {"status":"literature_search_complete","provider":"NCBI PubMed","sources":[x for x in (src,s) if x],"hit_count":int(d["count"]),"records":records,"limits":"Ranked candidate metadata and abstract signals only; not full methods or evidence of novelty."}
    except SourceUnavailable:
        try:
            result=p.literature(t);result["provider"]="Europe PMC fallback";return result
        except (SourceUnavailable,urllib.error.URLError,TimeoutError) as e:raise SourceUnavailable("Both bibliographic providers unavailable: "+str(e)) from e
def extract_sections(raw,pmc):
    root=ET.fromstring(raw);ids=[(x.get("pub-id-type"),x.text) for x in root.findall(".//article-id")]
    check(any(k in ("pmc","pmcid") and str(v).replace("PMC","")==pmc.replace("PMC","") for k,v in ids),"PMC identity mismatch")
    sections=[];access=set();links=set();terms=Counter()
    for s in root.findall(".//sec"):
        title=" ".join(s.findtext("title","").split())
        if not re.search(r"data avail|code avail|method|cohort|participant|sample|study design|source data",title,re.I):continue
        text=" ".join(s.itertext());sections.append({"title":title,"characters":len(text)})
        for x in s.iter():
            for k,v in x.attrib.items():
                if k.endswith("href") and v.startswith(("https://","http://")):links.add(v)
        access.update(re.findall(r"\b(?:GSE|GCST|PXD|PRJNA|E-MTAB-)\d+\b",text))
        for term in ("donor","paired","UK Biobank","China Kadoorie","controlled access","summary statistics","pseudobulk","genotype","publicly available","raw count","SoupX"):
            terms[term]+=text.lower().count(term.lower())
    return {"article_ids":ids,"review_sections":sections,"public_links":sorted(links)[:80],"accessions":sorted(access),"method_term_counts":dict(terms)}
def fulltext(t):
    pmc=t["source"];check(re.fullmatch(r"PMC\d+",pmc),"PMC identity")
    try:
        raw,src=eutils("efetch",db="pmc",id=pmc[3:],retmode="xml")
        out=extract_sections(raw,pmc)
        return {"status":"source_methods_inventory","source":src,**out,"limits":"Machine methods and availability inventory only; not access permission or scientific validation."}
    except (SourceUnavailable,b.Hold,ET.ParseError):
        try:return p.fulltext(t)
        except (SourceUnavailable,urllib.error.URLError,TimeoutError) as e:raise SourceUnavailable("Both fulltext providers unavailable: "+str(e)) from e
def paper(t):
    raw,src=eutils("efetch",db="pubmed",id=t["source"],retmode="xml")
    rec=pubmed_rows(raw,{t["source"]});check(len(rec)==1,"paper identity absent")
    result={"status":"paper_metadata_verified","source":src,"paper":rec[0],"limits":"Exact paper metadata; no clinical or biological assertion."}
    if rec[0].get("pmcid"):
        try:result["methods"]=fulltext({"source":rec[0]["pmcid"]});result["status"]="source_methods_inventory"
        except (SourceUnavailable,b.Hold,ET.ParseError) as e:result["methods_unavailable"]=str(e)
    return result
def geo(t):
    a=t["source"];u=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}/matrix/{a}_series_matrix.txt.gz"
    fields=defaultdict(list);h=hashlib.sha256();nb=0
    try:
        with urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"MasterDegreeResearch/4.0"}),timeout=45) as response:
            check(urllib.parse.urlsplit(response.geturl()).hostname=="ftp.ncbi.nlm.nih.gov","redirect")
            with gzip.GzipFile(fileobj=response) as z:
                for line in z:
                    nb+=len(line);check(nb<=20*1024**2,"metadata header cap");h.update(line);l=line.decode("utf-8","replace")
                    if l.startswith("!series_matrix_table_begin"):break
                    if l.startswith(("!Sample_","!Series_")):
                        r=next(csv.reader([l],delimiter="\t"));fields[r[0]].append(r[1:])
                else:raise b.Hold("metadata boundary absent")
    except (urllib.error.URLError,TimeoutError) as e:raise SourceUnavailable(str(e)) from e
    ids=fields["!Sample_geo_accession"][0];n=len(ids);check(n>0 and len(set(ids))==n and all(re.fullmatch(r"GSM\d+",i) for i in ids),"GSM identities")
    attrs=Counter();groups=Counter();proc=Counter();ident=defaultdict(Counter)
    for row in fields["!Sample_characteristics_ch1"]:
        for v in row:
            key,sep,val=v.partition(": ");attrs[key]+=1
            if key.lower() in {"disease","disease state","tissue","condition","diagnosis","sample type","group","cell line","time","status","site","site detail"} and sep:groups[(key,val)]+=1
            if re.fullmatch(r"(?:patient|individual|donor|subject)(?:[ _]?id| identifier)?",key,re.I) and sep:ident[key][val]+=1
    for row in fields["!Sample_data_processing"]:
        for v in row:
            for k in ("SoupX","raw count","RMA","Cell Ranger","normalized","ambient RNA","demuxlet"):
                if k.lower() in v.lower():proc[k]+=1
    return {"status":"source_qualified_only","source":{"url":u,"header_sha256":h.hexdigest(),"decompressed_header_bytes":nb,"scope":"header only"},"samples":n,"attribute_field_counts":dict(attrs),"group_counts":[{"key":k,"value":v,"n":n} for (k,v),n in groups.items()],"explicit_identity_fields":[{"field":k,"unique_labels":len(v),"multiplicity":dict(Counter(v.values()))} for k,v in ident.items()],"processing_mentions":dict(proc),"limits":"Metadata qualification only; no inferred pairs, no clinical claim, no patient-level identifiers exported."}
ANN={"GPL10558":"c914fdbe1130906ce3b9c97f5a75280591c89c617c168fb687c641f683e76b45","GPL570":"d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394"}
def annotate(gpl,genes):
    n=int(gpl[3:]);bucket="GPL"+(str(n//1000) if n>=1000 else "")+"nnn"
    raw,src=download(f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{bucket}/{gpl}/annot/{gpl}.annot.gz",32*1024**2,ANN[gpl])
    f=io.StringIO(gzip.decompress(raw).decode("utf-8","replace"))
    for l in f:
        if l.startswith("ID\t"):break
    else:raise b.Hold("annotation header missing")
    rr=csv.DictReader(f,fieldnames=l.rstrip("\r\n").split("\t"),delimiter="\t");out={}
    for row in rr:
        s=row.get("Gene symbol","")
        if s in genes:
            check(row["ID"] not in out,"duplicate target probe");out[row["ID"]]=s
    check(out,"no exact target probes")
    return out,src
def matrix(a):
    raw,src=download(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}/matrix/{a}_series_matrix.txt.gz",120*1024**2)
    f=io.StringIO(gzip.decompress(raw).decode("utf-8"));fields=b.header(f)
    ids=fields["!Sample_geo_accession"][0];check(len(ids)==len(set(ids)) and all(re.fullmatch(r"GSM\d+",i) for i in ids),"unique GSM")
    rr=csv.reader(f,delimiter="\t");head=next(rr)
    return fields,ids,rr,head,src
def panel24():
    x=json.loads((ROOT/"batch003_panel.json").read_text(encoding="utf8"));check(len(x)==24 and len({r["symbol"] for r in x})==24,"frozen 24")
    return [r["symbol"] for r in x]
def paired(t):
    a=t["source"];f,ids,rr,head,src=matrix(a);n=len(ids)
    contracts={"GSE76427":(167,52,"GPL10558","patient id","tissue","primary hepatocellular carcinoma tumor","adjacent non-tumor liver tissue",["SQLE","ACACA"],"RSN"),
               "GSE121248":(107,37,"GPL570","individual id","tissue","Tumor sample","Adjacent Normal sample",["SQLE","ACACA"],"log2"),
               "GSE47881":(89,44,"GPL570","patientid","time","post-training","pre-training",panel24(),"MAS 5.0"),
               "GSE31056":(96,None,"GPL10526","patient identifier","site detail","tumor","normal",["SPP1","CXCR4"],"BrainArray")}
    nn,expected,gpl,dkey,tkey,case,control,genes,proc=contracts[a]
    check(n==nn and set(b.one(f,"!Sample_platform_id",n))=={gpl},"sample/platform mismatch")
    check(any(proc.lower() in x.lower() for row in f["!Sample_data_processing"] for x in row),"processing contract")
    donor=b.attr(f,dkey,n);tissue=b.attr(f,tkey,n);groups=defaultdict(list)
    for i,(d,s) in enumerate(zip(donor,tissue)):
        if s in (case,control):
            check(bool(d) and d!="NA","missing explicit donor")
            groups[d].append((s,i))
    pairs=[]
    for z in groups.values():
        if len(z)==2 and {r[0] for r in z}=={case,control}:
            m=dict(z);pairs.append((m[case],m[control]))
    check(len(pairs)==expected if expected is not None else len(pairs)>=10,"paired identity count")
    if a=="GSE31056":
        # Alternative CDF: only exact Entrez-gene IDs (not standard probe annotations).
        ann={"kind":"author BrainArray Entrez-gene centric CDF","gene_ids":{"6696":"SPP1","7852":"CXCR4"}}
        probe=ann["gene_ids"]
    else:probe,ann=annotate(gpl,genes)
    v,rows=p.read_targets(rr,head,ids,probe)
    result=[]
    for k,g in sorted(probe.items()):
        values=v[k]
        if a=="GSE47881":
            check(min(values)>=0,"negative MAS5 signal");values=[math.log2(x+1) for x in values]
        ds=[values[i]-values[j] for i,j in pairs]
        result.append({"gene":g,"probe":k,**p.stats_paired(ds)})
    for x,q in zip(result,b.holm([x["sign_p"] for x in result])):x["holm_all_probes"]=q
    return {"status":"analysis_complete","source":src,"annotation":ann,"rows":rows,"pairs":len(pairs),"target_genes":genes,"missing_genes":sorted(set(genes)-set(probe.values())),"results":result,"scale":"log2(MAS5+1)" if a=="GSE47881" else "author normalized scale","limits":"Frozen panel exploratory paired analysis, explicit author keys only; no cross-platform pooling, causal, genetic or clinical claim; independent overlap not certified."}
def context_array(t):
    a=t["source"];f,ids,rr,head,src=matrix(a);n=len(ids)
    check(a=="GSE30784" and n==229 and set(b.one(f,"!Sample_platform_id",n))=={"GPL570"},"cohort contract")
    group=b.attr(f,"status",n);check(Counter(group)==Counter({"cancer":167,"control":45,"dysplasia":17}),"author group counts")
    probe,ann=annotate("GPL570",["SPP1","CXCR4"]);v,rows=p.read_targets(rr,head,ids,probe)
    out=[]
    for k,g in sorted(probe.items()):
        desc={s:{"n_arrays":group.count(s),"median":statistics.median([x for x,z in zip(v[k],group) if z==s])} for s in ("control","dysplasia","cancer")}
        out.append({"gene":g,"probe":k,"groups":desc,"cancer_minus_control_median":desc["cancer"]["median"]-desc["control"]["median"]})
    return {"status":"descriptive_analysis_complete","source":src,"annotation":ann,"rows":rows,"results":out,"limits":"Diagnosis context only, not lymph-node metastasis. Array-level descriptive medians; no independent patient assertion or p-value."}
def author_effects(t):
    a=t["source"];u=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}/suppl/{a}_DEG_RES_Post_vs_Pre.txt.gz"
    raw,src=download(u,10*1024**2,"d957a4a39bee384d16dafdc53ba0aca118d09c5deed502fa784b17660940c040")
    rr=csv.reader(io.StringIO(gzip.decompress(raw).decode("utf8")),delimiter="\t")
    h=next(rr);check(h==["baseMean","log2FoldChange","lfcSE","stat","pvalue","padj"],"author DEG schema")
    genes=panel24();found={};n=0
    for row in rr:
        check(len(row)==7,"author row width");n+=1
        if row[0] not in genes:continue
        check(row[0] not in found,"duplicate exact symbol")
        vals={}
        for k,v in zip(h,row[1:]):
            try:x=float(v);vals[k]=x if math.isfinite(x) else None
            except ValueError:vals[k]=None
        found[row[0]]=vals
    return {"status":"author_result_extracted","source":src,"rows":n,"fixed_genes":24,"matched":len(found),"missing":sorted(set(genes)-set(found)),"results":[{"gene":k,**v} for k,v in sorted(found.items())],"limits":"Author resistance pre/post summary only, not recomputed p-values or independent genetic/volume response replication."}
def ocular_design(t):
    a=t["source"];f,ids,rr,head,src=matrix(a);n=len(ids)
    check(n==17,"17 libraries")
    tissue=b.attr(f,"tissue",n);line=b.attr(f,"cell line",n);pas=b.attr(f,"genotype",n)
    count=Counter(zip(tissue,line,pas))
    return {"status":"source_qualified_only","source":src,"samples":n,"culture_native_by_glaucoma":[{"tissue":x,"label":y,"author_passage_field":z,"n":k} for (x,y,z),k in sorted(count.items())],"limits":"Author genotype field contains passage-like labels; no inferred donor, no disease comparison until cell/donor design qualified."}
def ckd_meta(t):
    a=t["source"];name=a+"_Kidney_Healthy-Injury_Cell_Atlas_scCv3_Metadata_03282022.txt.gz"
    raw,src=download(f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/{a}/suppl/{name}",20*1024**2,"7f90d8d00b0ebe4b52bcb01d1d87b0f291777706d4ef166f8903bf430b9592fe")
    rr=csv.reader(io.StringIO(gzip.decompress(raw).decode("utf8")),delimiter="\t");h=next(rr)
    # Author table has an unlabeled rowname column before metadata fields.
    if h and h[0]!="":h=[""]+h
    need=["patient","experiment","tissue_type","condition.l1","subclass.l1","sex","library"]
    check(all(k in h for k in need),"metadata columns")
    ix={k:h.index(k) for k in need};patients=defaultdict(Counter);exp=defaultdict(set);cond=defaultdict(set);n=0
    for row in rr:
        check(len(row)==len(h),"metadata row width");n+=1
        if row[ix["subclass.l1"]]!="PT" or row[ix["condition.l1"]] not in ("CKD","Ref"):continue
        d=row[ix["patient"]];c=row[ix["condition.l1"]];e=row[ix["experiment"]]
        check(d not in ("","NA") and e not in ("","NA"),"missing author patient/experiment")
        patients[d][c]+=1;exp[e].add(d);cond[e].add(c)
    check(n==109741 and all(len(v)==1 for v in patients.values()),"cell or condition contract")
    out={str(th):dict(Counter(next(iter(v)) for v in patients.values() if sum(v.values())>=th)) for th in (20,50,100)}
    return {"status":"design_qualification_complete","source":src,"cells":n,"PT_patient_count":len(patients),"experiment_levels":len(exp),"experiments_shared_by_patients":sum(len(v)>1 for v in exp.values()),"experiments_shared_by_conditions":sum(len(v)>1 for v in cond.values()),"eligible_patients":out,"limits":"Experiment may be nested specimen rather than batch. No expression analysis or confounding adjustment inferred. Fractional values preclude raw-count NB; review independent technical grouping."}
def zenodo_record(t):
    r,src=download("https://zenodo.org/api/records/"+t["source"],8*1024**2);j=json.loads(r)
    check(str(j.get("id"))==t["source"],"Zenodo record ID")
    return {"status":"source_qualified_only","source":src,"title":j.get("metadata",{}).get("title"),"access_right":j.get("metadata",{}).get("access_right"),"files":[{"name":x.get("key"),"bytes":x.get("size"),"checksum":x.get("checksum")} for x in j.get("files",[])],"limits":"Publisher file inventory; no code execution, complete testing or access inference."}
def gene(t):
    raw,src=eutils("esummary",db="gene",id=t["source"],retmode="json");j=json.loads(raw)["result"][t["source"]]
    check(j.get("name")=="GCC2" and j.get("organism",{}).get("taxid")==9606,"human GCC2 identity mismatch")
    return {"status":"source_qualified_only","source":src,"GeneID":t["source"],"symbol":j.get("name"),"description":j.get("description"),"aliases":j.get("otheraliases"),"chromosome":j.get("chromosome"),"limits":"Gene identity only; UniProt Q8IWJ2 and Ensembl ENSG00000135968 were previously verified. No inference of pQTL coverage."}
def synthesis(t):
    prior=json.loads((ROOT/"batch004_prior.json").read_text(encoding="utf8"))
    old={r["task"]:r for r in prior["batch003"]["results"]}
    b2={r["task"]:r for r in prior["batch002"]["results"]}
    topic=t["topic"]
    if topic=="hcc":
        a=old["hcc-basel-pairs"];c=b2["hcc"]
        out=[{"gene":g,"basel_mean_deltas":[x["mean"] for x in a["results"] if x["gene"]==g],"TIGER_HCC_mean_deltas":[x["hcc"]["mean_delta"] for x in c["results"] if x["gene"]==g],"TIGER_CCA_mean_deltas":[x["cca"]["mean_delta"] for x in c["results"] if x["gene"]==g]} for g in ("SQLE","ACACA")]
        return {"status":"aggregate_comparison_complete","cohorts":[{"name":"Basel","pairs":a["pairs"]},{"name":"TIGER-LC HCC","pairs":c["hcc_pairs"]},{"name":"TIGER-LC CCA","pairs":c["cca_pairs"]}],"results":out,"limits":"Direction comparison, no effect-size pooling or overlap certification."}
    if topic=="ocular":
        a=old["ocular-tgf-fixed13"];c=b2["ocular"];d={x["gene_id"]:x for x in c["results"]}
        out=[{"gene":x["symbol"],"TGF_mean_delta":x.get("mean_delta"),"DEX_direction_stable":d[x["gene_id"]]["stable_across_all"],"TGF_matches_DEX_expected":x["mean_delta"]*x["expected_sign"]>0 if "mean_delta" in x else None} for x in a["results"]]
        return {"status":"aggregate_comparison_complete","results":out,"TGF_direction_matches":sum(x["TGF_matches_DEX_expected"] is True for x in out),"fixed_n":13,"limits":"Distinct perturbations and selected panel. Descriptive comparison, not replication or causal contrast."}
    if topic=="oral":
        a=old["oral-independent-primary"];c=b2["oral"]
        return {"status":"aggregate_comparison_complete","results":[{"gene":g,"GSE176221_logFC":[x["log2FC"] for x in c["results"] if x["gene"]==g],"GSE2280_log_signal_delta":[x["mean_log2_signal_plus1_delta"] for x in a["results"] if x["gene"]==g]} for g in ("SPP1","CXCR4")],"limits":"Small bulk cohorts and different platform/eligibility; no cell-type or causal inference."}
    a=old["muscle-fixed24"];rows=a["results"]
    return {"status":"aggregate_comparison_complete","fixed_panel":24,"fixed_family":72,"by_contrast":[{"contrast":k,"tested":sum(x["status"]=="tested" for x in rows if x["contrast"]==k),"holm_significant":sum(x.get("holm_72",1)<.05 for x in rows if x["contrast"]==k),"nominal_p_lt_05":sum(x.get("p",1)<.05 for x in rows if x["contrast"]==k)} for k in sorted({x["contrast"] for x in rows})],"limits":"Existing aggregate results, no new expression or MR, no selecting nominal hits."}
HANDLERS={"literature":literature,"fulltext":fulltext,"geo":geo,"paper":paper,"paired":paired,"context_array":context_array,"author_effects":author_effects,"ocular_design":ocular_design,"ckd_meta":ckd_meta,"zenodo_record":zenodo_record,"gene":gene,"synthesis":synthesis}
def main():
    ts=registry()
    if sys.argv[1]=="plan":
        print(json.dumps({"include":[{"id":t["id"],"runtime":"stats" if t["kind"]=="paired" else "py"} for t in ts]},separators=(",",":")));return
    t=next(x for x in ts if x["id"]==sys.argv[1]);OUT.parent.mkdir(exist_ok=True)
    base={"task":t["id"],"topic":t["topic"],"kind":t["kind"],"task_sha256":digest(t),"scientific_status":"HOLD"}
    def save(x):OUT.write_text(json.dumps({**x,**base},indent=2,allow_nan=False)+"\n",encoding="utf8")
    save({"status":"started"})
    try:save(HANDLERS[t["kind"]](t))
    except (b.Hold,SourceUnavailable) as e:save({"status":"blocked","reason":str(e)[:500]})
    except Exception as e:save({"status":"failed","reason":type(e).__name__+": "+str(e)[:400]});raise
if __name__=="__main__":main()

