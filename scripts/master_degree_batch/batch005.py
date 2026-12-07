"""Batch005: evidence identity repair and new cohort analyses. Aggregate public data only."""
import csv,gzip,hashlib,io,json,math,re,statistics,sys,urllib.parse,xml.etree.ElementTree as ET,zipfile
from collections import Counter,defaultdict
from pathlib import Path
import batch002 as b
import batch003 as p
import batch004 as q
ROOT=Path(__file__).resolve().parent
OUT=Path("results/result.json")
REG=ROOT/"batch005_registry.json"
PRIOR=ROOT/"batch005_prior.json"
LIPID=["SQLE","ACACA","FASN","SCD","HMGCR","HMGCS1","LDLR","SREBF1","SREBF2","ACACB","ACLY","DHCR7"]
TOPICS={"hcc","ocular","ckd","oral","muscle","skin","metabolic"}
def check(x,msg):b.require(x,msg)
def digest(t):return q.digest(t)
def prior():
    return json.loads(PRIOR.read_text(encoding="utf8"))
def registry():
    x=json.loads(REG.read_text(encoding="utf8"))
    check(0<len(x)<=64 and len({t["id"] for t in x})==len(x),"invalid registry")
    check(all(re.fullmatch(r"[a-z0-9-]+",t["id"]) and t["kind"] in HANDLERS and t["topic"] in TOPICS for t in x),"invalid task")
    return x
def geo_files(t):
    a=t["source"];check(re.fullmatch(r"GSE\d+",a),"GEO identity")
    u="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?"+urllib.parse.urlencode({"acc":a,"targ":"self","form":"text","view":"full"})
    raw,src=q.download(u,12*1024**2)
    fields=defaultdict(list)
    for line in raw.decode("utf8","replace").splitlines():
        if " = " in line:
            k,v=line.split(" = ",1)
            if k.startswith(("!Series_","^SERIES")):fields[k].append(v)
    check(a in fields.get("^SERIES",[]) or a in fields.get("!Series_geo_accession",[]),"series identity missing")
    files=[]
    for v in fields.get("!Series_supplementary_file",[]):
        if urllib.parse.urlsplit(v).hostname=="ftp.ncbi.nlm.nih.gov" and f"/{a}/suppl/" in v:
            f=urllib.parse.urlsplit(v).path.rsplit("/",1)[-1]
            files.append({"name":f,"url":v.replace("ftp://","https://",1),"candidate_type":"matrix_or_counts" if re.search(r"count|matrix|mtx|h5|rds|expression|tsv|csv",f,re.I) else "other"})
    return {"status":"source_qualified_only","source":src,"accession":a,"title":fields.get("!Series_title",[]),"pubmed":fields.get("!Series_pubmed_id",[]),"sample_count":len(fields.get("!Series_sample_id",[])),"supplements":files,"limits":"Public series manifest only. File naming is not evidence of integer counts, donor identity or approved access; no raw FASTQ download."}
def pmc_article(raw,pmid,doi=None):
    root=ET.fromstring(raw);arts=[root] if root.tag=="article" else root.findall("./article")
    for art in arts:
        meta=art.find("./front/article-meta")
        if meta is None:continue
        ids={x.get("pub-id-type"):str(x.text or "").strip() for x in meta.findall("./article-id")}
        if ids.get("pmid")!=pmid:continue
        if doi and ids.get("doi") and ids["doi"].lower()!=doi.lower():continue
        return art,ids
    raise b.Hold("fulltext article PMID/DOI mismatch")
def article(t):
    pmid=t["source"]
    raw,src=q.eutils("efetch",db="pubmed",id=pmid,retmode="xml")
    r=q.pubmed_rows(raw,{pmid});check(len(r)==1,"missing exact PMID")
    r=r[0]
    if t.get("expected_title"):
        norm=lambda s:re.sub(r"\W+","",s.lower())
        check(norm(r["title"])==norm(t["expected_title"]),"PubMed title changed; adjudication required")
    # NCBI link resolver independently establishes candidates, not stale PMC identifier.
    candidates=[];sources=[src]
    try:
        x,ls=q.eutils("elink",dbfrom="pubmed",db="pmc",id=pmid,linkname="pubmed_pmc",retmode="xml")
        sources.append(ls)
        tree=ET.fromstring(x)
        candidates=list(dict.fromkeys(v.text for v in tree.findall(".//LinkSetDb/Link/Id") if v.text and v.text.isdigit()))[:3]
    except (q.SourceUnavailable,ET.ParseError):pass
    if not candidates and r.get("pmcid") and re.fullmatch(r"PMC\d+",r["pmcid"]):candidates=[r["pmcid"][3:]]
    errors=[]
    for c in candidates:
        try:
            x,ps=q.eutils("efetch",db="pmc",id=c,retmode="xml")
            art,ids=pmc_article(x,pmid,r.get("doi"))
            sources.append(ps)
            # All extraction on the verified article, never unrelated PMC or cited articles.
            secs=[];acc=set();links=set();counts=Counter()
            for sec in art.findall(".//sec"):
                title=" ".join(sec.findtext("title","").split())
                if not re.search(r"method|data avail|code avail|participant|cohort|study design|sample|source data",title,re.I):continue
                text=" ".join(sec.itertext())
                secs.append({"title":title,"characters":len(text)})
                acc.update(re.findall(r"\b(?:GSE|GCST|PXD|PRJNA|E-MTAB-)\d+\b",text))
                for z in sec.iter():
                    for k,v in z.attrib.items():
                        if k.endswith("href") and v.startswith(("https://","http://")):links.add(v)
                for term in ("donor","paired","pseudobulk","randomized","longitudinal","controlled access","raw count","SoupX","validation","replication","cohort","proteomics","RNA-seq"):
                    counts[term]+=text.lower().count(term.lower())
            return {"status":"verified_methods_inventory","sources":sources,"paper":r,"article_ids":ids,"sections":secs,"accessions":sorted(acc),"links":sorted(links)[:60],"design_term_counts":dict(counts),"limits":"Verified article identity and methods/source inventory, not a human-reviewed design or biological conclusion."}
        except (q.SourceUnavailable,b.Hold,ET.ParseError) as e:errors.append(str(e)[:150])
    return {"status":"paper_metadata_verified","sources":sources,"paper":r,"fulltext_status":"HOLD","rejected_or_unavailable_fulltext":errors,"limits":"No methods from an unrelated or inaccessible article; not scientific review."}
def paper_audit(t):
    rows=prior()["batch004"]["results"]
    out=[]
    for r in rows:
        if r["topic"]!=t["topic"] or "methods" not in r:continue
        pmid=r.get("paper",{}).get("pmid")
        ids=[str(v) for k,v in r["methods"].get("article_ids",[]) if k=="pmid"]
        out.append({"task":r["task"],"expected_pmid":pmid,"observed_pmids":ids,"identity_match":bool(pmid and ids==[pmid])})
    return {"status":"aggregate_comparison_complete","results":out,"mismatches":sum(not x["identity_match"] for x in out),"limits":"Prior nested methods are invalid for mismatched articles; original receipts retained. Direct standalone PMC tasks not judged here."}
def annotate(gpl,genes):
    if gpl=="GPL6244":
        q.ANN[gpl]="99ee70f87e02c75ff1c8dc57b6c40c0482c7ef2760e004301315ac34344ac6dc"
    return q.annotate(gpl,genes)
def hcc_pairs(t):
    a=t["source"];f,ids,reader,head,src=q.matrix(a);n=len(ids)
    if a=="GSE39791":
        gpl="GPL10558";check(n==144,"144 arrays")
        title=b.one(f,"!Sample_title",n);tissue=b.attr(f,"tissue",n);check(set(tissue)=={"tumor","non-tumor"},"tissue")
        rows=[]
        for v,s in zip(title,tissue):
            m=re.fullmatch(r"((?:KM|KU)_\d+)(T|N)",v);check(m and (m[2]=="T")== (s=="tumor"),"author pair title/tissue mismatch")
            rows.append((m[1],s=="tumor"))
        expected=72;scale="author log2 quantile normalized"
    elif a=="GSE76427":
        gpl="GPL10558";check(n==167,"167 arrays")
        tissue=b.attr(f,"tissue",n);check(set(tissue)=={"primary hepatocellular carcinoma tumor","adjacent non-tumor liver tissue"},"tissue")
        rows=list(zip(b.attr(f,"patient id",n),[s=="primary hepatocellular carcinoma tumor" for s in tissue]))
        expected=52;scale="author RSN signal; per-probe sign, no pooling"
    elif a=="GSE121248":
        gpl="GPL570";check(n==107,"107 arrays");tissue=b.attr(f,"tissue",n);check(set(tissue)=={"Tumor sample","Adjacent Normal sample"},"tissue")
        rows=list(zip(b.attr(f,"individual id",n),[s=="Tumor sample" for s in tissue]));expected=37;scale="author log2 RMA"
    elif a=="GSE64041":
        gpl="GPL6244";check(n==125,"125 arrays");titles=b.one(f,"!Sample_title",n);source=b.one(f,"!Sample_source_name_ch1",n);rows=[]
        for v,s in zip(titles,source):
            if re.fullmatch(r"normal[1-5]",v):check(s=="normal liver biopsy","normal source");rows.append((None,None));continue
            m=re.fullmatch(r"patient (\d+) (non-tumor|tumor)",v);check(m and s==("tumor biopsy from hepatocellular carcinoma patient" if m[2]=="tumor" else "liver parenchyma biopsy from hepatocellular carcinoma patient"),"author pair")
            rows.append((m[1],m[2]=="tumor"))
        expected=60;scale="author RMA"
    else:raise b.Hold("unreviewed paired cohort")
    check(set(b.one(f,"!Sample_platform_id",n))=={gpl},"platform")
    g=defaultdict(dict)
    for i,(d,s) in enumerate(rows):
        if d is None:continue
        check(bool(d) and s not in g[d],"duplicate donor/tissue");g[d][s]=i
    pairs=[(v[True],v[False]) for v in g.values() if set(v)=={True,False}]
    check(len(pairs)==expected,"pair count mismatch")
    # Predefined panel separate from original primary 2 genes. All exact probes reported.
    genes=LIPID;probes,ann=annotate(gpl,genes);v,rows=p.read_targets(reader,head,ids,probes)
    result=[]
    for key,gene in sorted(probes.items()):
        ds=[v[key][i]-v[key][j] for i,j in pairs]
        result.append({"gene":gene,"probe":key,**p.stats_paired(ds)})
    for r,padj in zip(result,b.holm([x["sign_p"] for x in result])):r["holm_all_probes"]=padj
    gene_summary=[]
    for gene in genes:
        z=[x for x in result if x["gene"]==gene]
        gene_summary.append({"gene":gene,"probes":len(z),"positive_probes":sum(x["mean"]>0 for x in z),"negative_probes":sum(x["mean"]<0 for x in z),"holm_lt_05":sum(x["holm_all_probes"]<.05 for x in z)})
    return {"status":"analysis_complete","source":src,"annotation":ann,"pairs":len(pairs),"matrix_rows":rows,"panel":genes,"gene_summary":gene_summary,"results":result,"scale":scale,"limits":"Exploratory 12-gene lipid panel; all exact probes, Holm across tested probes. Not pathway enrichment, no cross-platform effect pooling, no certified cohort non-overlap."}
def oral_margin(t):
    a=t["source"];f,ids,reader,head,src=q.matrix(a);n=len(ids)
    check(n==96 and set(b.one(f,"!Sample_platform_id",n))=={"GPL10526"},"cohort/platform")
    check(any("BrainArray" in s for row in f["!Sample_data_processing"] for s in row),"alternative CDF")
    g=defaultdict(list)
    for i,(d,s) in enumerate(zip(b.attr(f,"patient identifier",n),b.attr(f,"site detail",n))):
        if s in ("tumor","normal"):g[d].append((s,i))
    pairs=[]
    for z in g.values():
        if len(z)==2 and {s for s,_ in z}=={"tumor","normal"}:
            m=dict(z);pairs.append((m["tumor"],m["normal"]))
    check(len(pairs)>=10,"eligible exact pairs")
    probes={"6696_at":"SPP1","7852_at":"CXCR4"}
    v,rows=p.read_targets(reader,head,ids,probes)
    out=[{"gene":g,"probe":k,**p.stats_paired([v[k][i]-v[k][j] for i,j in pairs])} for k,g in probes.items()]
    for r,padj in zip(out,b.holm([x["sign_p"] for x in out])):r["holm_two"]=padj
    return {"status":"analysis_complete","source":src,"pairs":len(pairs),"rows":rows,"results":out,"limits":"BrainArray official Entrez_at IDs; normal surgical margin vs tumor, not lymph-node metastasis. Exact single pair per author patient, no margin pooling."}
def muscle_counts(t):
    a="GSE97084";f,ids,reader,head,meta=q.matrix(a);n=len(ids)
    check(n==103,"103 author samples")
    title=b.one(f,"!Sample_title",n);ex=b.attr(f,"exercise type",n);tim=b.attr(f,"biopsy timepoint",n);age=b.attr(f,"age",n)
    groups=defaultdict(dict);wanted={}
    for v,e,s,ag in zip(title,ex,tim,age):
        if e!="Resistance":continue
        m=re.fullmatch(r"(\d+)([AB]) (Young|Old) Resistance (PreTraining|PostTraining)",v)
        check(m and m[3]==ag and m[4]==s and (m[2]=="A")== (s=="PreTraining"),"author RT title/attributes")
        key=m[1]+m[2];check(key not in wanted and s not in groups[m[1]],"duplicate participant/time")
        wanted[key]=ag;groups[m[1]][s]=key
    check(len(wanted)==36 and len(groups)==18 and all(set(z)=={"PreTraining","PostTraining"} for z in groups.values()),"18 exact RT pairs")
    panel=json.loads((ROOT/"batch003_panel.json").read_text(encoding="utf8"));targets={z["id"]:z["symbol"] for z in panel}
    allgenes=None;values={};lib={};sources=[meta];seen_cols=set()
    for name in ("GSE97084_GeneCount_raw.tsv.gz","GSE97084_GeneCount_raw_2.tsv.gz"):
        raw,src=q.download(f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE97nnn/{a}/suppl/{name}",12*1024**2);sources.append(src)
        rr=csv.reader(io.StringIO(gzip.decompress(raw).decode("utf8")),delimiter="\t");h=next(rr)
        while h and h[-1]=="":h.pop()
        check(h[:6]==["Chr","GeneID","GeneName","Start","Stop","CodingLength"] and len(h)==len(set(h)),"count header")
        cols={}
        for i,c in enumerate(h[6:],6):
            m=re.fullmatch(r"s_(\d+[A-Za-z])-180_GeneCount",c);check(m,"unreviewed count column")
            k=m[1].upper()
            if k in wanted:check(k not in seen_cols,"duplicate RT count column");seen_cols.add(k);cols[k]=i;lib[k]=0
        genes=set()
        for row in rr:
            while row and row[-1]=="":row.pop()
            check(len(row)==len(h) and row[1] not in genes,"matrix row width/ID");genes.add(row[1])
            for k,i in cols.items():
                v=int(row[i]);check(v>=0,"negative count");lib[k]+=v
                if row[1] in targets:values.setdefault(row[1],{})[k]=v
        if allgenes is None:allgenes=genes
        else:check(allgenes==genes,"gene sets across count files differ")
    check(seen_cols==set(wanted) and min(lib.values())>0,"missing count sample or zero library")
    result=[]
    for gid,gene in targets.items():
        if gid not in values or set(values[gid])!=set(wanted):
            result.append({"gene":gene,"id":gid,"status":"missing"});continue
        v=values[gid]
        if sum(v.values())==0:result.append({"gene":gene,"id":gid,"status":"all_zero"});continue
        ds=[]
        for group in groups.values():
            x=group["PreTraining"];y=group["PostTraining"]
            ds.append(math.log2((v[y]/lib[y]*1e6+1)/(v[x]/lib[x]*1e6+1)))
        result.append({"gene":gene,"id":gid,"status":"tested",**p.stats_paired(ds)})
    for z,padj in zip(result,b.holm([x.get("sign_p",1) for x in result])):z["holm_fixed24"]=padj
    return {"status":"analysis_complete","sources":sources,"participants":18,"samples":36,"genes":len(allgenes),"results":result,"limits":"Fixed24 paired descriptive logCPM and sign tests (Holm24) in resistance-only intervention; no genotype or volume-specific inference, no raw-count NB claim."}
def ocular_tgf(t):
    a="GSE236302";name=a+"_raw_counts.csv.gz";u=f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE236nnn/{a}/suppl/"
    raw,rs=q.download(u+name,10*1024**2,"dd990fd8431d28d13e555e209985ec3313f84faa8e82646a70e3fa4c9f1a1f28")
    md,ms=q.download(u+a+"_sample_metadata.csv.gz",1024**2,"9a03030c4092174b725b4d28d144af3bd90ce3fc373e435994bd7f5c79919500")
    m=list(csv.DictReader(io.StringIO(gzip.decompress(md).decode()),delimiter=";"));groups=defaultdict(dict)
    for x in m:check(x["condition"] not in groups[x["replicate"]],"duplicate author block");groups[x["replicate"]][x["condition"]]=x["sample_id"]
    pairs=[(z["TGF"],z["CTL"]) for z in groups.values() if set(z)=={"TGF","CTL"}];check(len(m)==15 and len(pairs)==7,"seven blocks")
    rr=csv.reader(io.StringIO(gzip.decompress(raw).decode()),delimiter=";");hdr=next(rr)
    check(hdr[0]=="gene_id" and len(set(hdr))==16 and set(hdr[1:])=={x["sample_id"] for x in m},"count join")
    panel=json.loads((ROOT/"batch002_fixed.json").read_text(encoding="utf8"))["ocular"];targets={x["gene_id"]:x for x in panel}
    lib=[0]*15;found={};genes=set()
    for row in rr:
        check(len(row)==16 and row[0] not in genes,"row ID");genes.add(row[0]);v=list(map(int,row[1:]));check(min(v)>=0,"negative count")
        lib=[x+y for x,y in zip(lib,v)]
        if row[0] in targets:found[row[0]]=v
    check(min(lib)>0 and len(found)==13,"fixed13 coverage")
    out=[]
    for g in panel:
        v=found[g["gene_id"]];x={s:v[i]/lib[i]*1e6 for i,s in enumerate(hdr[1:])}
        # New paired rank-based / pseudocount sensitivity with 7 author blocks; not donor inference.
        sc=[]
        for pc in (.1,1.,2.):
            d=[math.log2((x[y]+pc)/(x[z]+pc)) for y,z in pairs]
            sc.append({"pseudocount":pc,**p.stats_paired(d)})
        out.append({**g,"scenarios":sc,"direction_stable":all(s["mean"]>0 for s in sc) or all(s["mean"]<0 for s in sc)})
    for r,padj in zip(out,b.holm([x["scenarios"][1]["sign_p"] for x in out])):r["holm_fixed13_pc1"]=padj
    return {"status":"analysis_complete","sources":[rs,ms],"author_blocks":7,"genes":len(genes),"results":out,"limits":"TGF-beta2 explants, paired author replicate blocks, not certified donors or DEX replication; sign-test sensitivity descriptive/exploratory only."}
def archive(t):
    # Only publisher archive metadata/text, never extract or execute untrusted code.
    name="zzwang1030/skin_pQTL-v1.0.zip"
    raw,src=q.download("https://zenodo.org/api/records/21234831/files/"+urllib.parse.quote(name,safe="")+"/content",80*1024**2,"e6352f8ed30b2ad6a765fe8ecbaa636e","md5")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        infos=z.infolist();check(len(infos)<=5000,"archive file count bound")
        check(sum(i.file_size for i in infos)<800*1024**2,"archive decompression bound")
        out=[];terms=("GCC2","Q8IWJ2","ENSG00000135968","pval_nominal","cis","FDR","qvalue","significant")
        for i in infos:
            if i.is_dir() or i.file_size>512*1024 or not re.search(r"\.(?:r|py|sh|md|txt|Rmd)$",i.filename,re.I):continue
            if i.file_size and i.compress_size and i.file_size/i.compress_size>1000:continue
            text=z.read(i).decode("utf8","replace")
            c={k:len(re.findall(re.escape(k),text,re.I)) for k in terms}
            if any(c.values()):out.append({"path":i.filename,"bytes":i.file_size,"term_counts":c})
        return {"status":"source_qualified_only","source":src,"archive_files":len(infos),"matched_text_files":out[:100],"limits":"Static source inventory only; no code execution, no pQTL effects or completeness inference."}
def ckb_workbook(t):
    import openpyxl
    raw,src=q.download("https://zenodo.org/api/records/21503247/files/"+urllib.parse.quote("Supplementary Tables.xlsx",safe="")+"/content",50*1024**2,"f6fa99840ed0a7bee08b5db067032be4","md5")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:check(sum(i.file_size for i in z.infolist())<500*1024**2,"workbook decompression bound")
    w=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True);sheets=[]
    for sh in w.worksheets:
        sample=[]
        for row in sh.iter_rows(min_row=1,max_row=5,max_col=min(sh.max_column or 50,50),values_only=True):
            sample.append([str(x)[:100] if x is not None else "" for x in row])
        # Report only headers and row/column dimensions, not variant/effect/person data.
        candidates=[[v for v in row if re.search(r"protein|uniprot|gene|assay|phenotype|trait|outcome|ancestry|cohort|variant|snp|effect|p.value|pval",v,re.I)] for row in sample]
        sheets.append({"sheet":sh.title,"rows":sh.max_row,"columns":sh.max_column,"possible_header_terms":[z for z in candidates if z][:2]})
    w.close()
    return {"status":"source_qualified_only","source":src,"sheets":sheets,"limits":"Publisher workbook schema only; no new MR, no individual-level data, no assumption of complete cis summary."}
def integrate(t):
    j=prior();r4={r["task"]:r for r in j["batch004"]["results"]};r3={r["task"]:r for r in j["batch003"]["results"]};r2={r["task"]:r for r in j["batch002"]["results"]};topic=t["topic"]
    if topic=="hcc":
        d=[("TIGER-LC",58,[{"gene":z["gene"],"mean":z["hcc"]["mean_delta"],"p":None} for z in r2["hcc"]["results"]]),("Basel",60,[{**z,"p":z["holm_all_probes"]} for z in r3["hcc-basel-pairs"]["results"]])]
        for k in ("hcc-hbv-paired","hcc-singapore-paired"):
            a=r4[k];d.append((k,a["pairs"],[{**z,"p":z["holm_all_probes"]} for z in a["results"]]))
        out=[{"cohort":k,"pairs":n,"genes":[{"gene":g,"n_probes":sum(x["gene"]==g for x in z),"positive":sum(x["gene"]==g and x["mean"]>0 for x in z),"adjusted_lt_05":sum(x["gene"]==g and x.get("p") is not None and x["p"]<.05 for x in z)} for g in ("SQLE","ACACA")]} for k,n,z in d]
        return {"status":"aggregate_comparison_complete","results":out,"limits":"Cohort/probe-level direction audit; no pooling or confirmed independent participant total; TIGER paired-adjusted P not carried in this receipt."}
    if topic=="muscle":
        a=r4["muscle-author-effects"];d=r4["muscle-derby-paired"];z=r3["muscle-fixed24"]
        out=[]
        for g in q.panel24():
            x=[r["mean"] for r in d["results"] if r["gene"]==g];y=[r["log2FoldChange"] for r in a["results"] if r["gene"]==g and r["log2FoldChange"] is not None]
            k=[r["log2FC"] for r in z["results"] if r["gene"]==g and r["contrast"]=="four_minus_baseline" and r["status"]=="tested"]
            out.append({"gene":g,"Derby_probe_signs":[(v>0)-(v<0) for v in x],"author_postpre_signs":[(v>0)-(v<0) for v in y],"volume_four_vs_baseline_signs":[(v>0)-(v<0) for v in k]})
        return {"status":"aggregate_comparison_complete","results":out,"limits":"Pre/post direction only; heterogeneous assays and intervention; no selecting favorable probes or genetic replication."}
    if topic=="oral":
        d=r4["oral-dysplasia-context"]["results"];z=r4["oral-crosscohort-direction"]["results"]
        return {"status":"aggregate_comparison_complete","diagnosis_context":[{"gene":x["gene"],"probe":x["probe"],"monotone_medians":x["groups"]["control"]["median"]<=x["groups"]["dysplasia"]["median"]<=x["groups"]["cancer"]["median"]} for x in d],"node_status":z,"limits":"Diagnosis progression context differs from nodal status. Direction disagreement retained; no clinical predictor."}
    if topic=="ocular":
        a=r3["ocular-tgf-fixed13"];z=r2["ocular"]
        return {"status":"aggregate_comparison_complete","fixed13":13,"tgf_opposite_and_loo_stable":[x["symbol"] for x in a["results"] if x.get("mean_delta",0)*x["expected_sign"]<0 and all(v*x["expected_sign"]<0 for v in x["loo_range"])],"dex_stable":z["stable_genes"],"limits":"Selected genes and distinct perturbations; cannot establish specificity without factorial experiment."}
    if topic=="ckd":
        a=r3["ckd-corrected-descriptive"];z=r4["ckd-experiment-nesting"]
        return {"status":"aggregate_comparison_complete","fractional_values":a["fractional_values"],"thresholds":a["thresholds"],"experiment_shared_by_patients":z["experiments_shared_by_patients"],"limits":"Experiment is nested in patient, not necessarily shared technical batch. No raw-count NB or arbitrary donor-level substitution. Alternate design needed."}
    if topic=="skin":
        a=r3["skin-pqtl-coverage"];z=r3["skin-eqtl-coverage"]
        return {"status":"aggregate_comparison_complete","pQTL_rows":a["rows"],"pQTL_exact":a["fixed_target_exact_rows"],"eQTL_rows":z["rows"],"eQTL_exact":z["fixed_target_exact_rows"],"limits":"No exact target records in released summaries; not evidence of biological null or not measured. Need assay roster and author file scope."}
    a=r4["metabolic-ckb-aggregate"]
    return {"status":"aggregate_comparison_complete","source_title":a["title"],"public_files":a["files"],"limits":"Author aggregate sources available, no new MR or controlled individual data; source inventory is not phenotype validation."}
HANDLERS={"geo_files":geo_files,"article":article,"paper_audit":paper_audit,"hcc_pairs":hcc_pairs,"oral_margin":oral_margin,"muscle_counts":muscle_counts,"ocular_tgf":ocular_tgf,"archive":archive,"ckb_workbook":ckb_workbook,"integrate":integrate}
def main():
    ts=registry()
    if sys.argv[1]=="plan":
        print(json.dumps({"include":[{"id":t["id"],"runtime":"stats" if t["kind"] in ("hcc_pairs","oral_margin","muscle_counts","ocular_tgf") else "xlsx" if t["kind"]=="ckb_workbook" else "py"} for t in ts]},separators=(",",":")));return
    t=next(x for x in ts if x["id"]==sys.argv[1]);OUT.parent.mkdir(exist_ok=True)
    base={"task":t["id"],"topic":t["topic"],"kind":t["kind"],"task_sha256":digest(t),"scientific_status":"HOLD"}
    def save(x):OUT.write_text(json.dumps({**x,**base},indent=2,allow_nan=False)+"\n",encoding="utf8")
    save({"status":"started"})
    try:save(HANDLERS[t["kind"]](t))
    except (b.Hold,q.SourceUnavailable) as e:save({"status":"blocked","reason":str(e)[:500]})
    except Exception as e:save({"status":"failed","reason":type(e).__name__+": "+str(e)[:400]});raise
if __name__=="__main__":main()

