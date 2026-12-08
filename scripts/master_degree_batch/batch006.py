"""Batch006: public, bounded, aggregate-only analyses and independent evidence checks."""
import csv,gzip,io,json,math,re,statistics,sys,urllib.parse,zipfile,xml.etree.ElementTree as ET
from collections import Counter,defaultdict
from pathlib import Path
import batch002 as b
import batch003 as p
import batch004 as q
import batch005 as prev
ROOT=Path(__file__).resolve().parent
REG=ROOT/"batch006_registry.json"
PRIOR=ROOT/"batch006_prior.json"
OUT=Path("results/result.json")
TOPICS=prev.TOPICS
def check(ok,msg):b.require(ok,msg)
def prior():return json.loads(PRIOR.read_text(encoding="utf8"))
def reg():
    x=json.loads(REG.read_text(encoding="utf8"))
    check(len(x)==64 and len({t["id"] for t in x})==64,"registry length or duplicate")
    check(all(t["topic"] in TOPICS and t["kind"] in HANDLERS and re.fullmatch(r"[a-z0-9-]+",t["id"]) for t in x),"invalid registry")
    return x
def normalized(s):return re.sub(r"\W+","",str(s).lower())
def epmc(t):
    pmid=t["source"]
    query=urllib.parse.urlencode({"query":"EXT_ID:"+pmid+" AND SRC:MED","format":"json","resultType":"core","pageSize":5})
    raw,src=q.download("https://www.ebi.ac.uk/europepmc/webservices/rest/search?"+query,8*1024**2)
    rows=json.loads(raw).get("resultList",{}).get("result",[])
    rows=[x for x in rows if x.get("source")=="MED" and str(x.get("pmid",x.get("id")))==pmid]
    check(len(rows)==1,"independent provider did not return one exact MED PMID")
    x=rows[0]
    check(normalized(x.get("title",""))==normalized(t["expected_title"]),"independent provider title differs")
    doi=str(x.get("doi","")).strip();pmc=str(x.get("pmcid","")).strip()
    out={"status":"independent_metadata_verified","source":src,"paper":{"pmid":pmid,"title":x["title"],"doi":doi or None,"pmcid":pmc or None,"year":x.get("pubYear")},"previous_doi":t.get("previous_doi"),"doi_disagreement":bool(t.get("previous_doi") and doi and doi.lower()!=t["previous_doi"].lower()),"limits":"Independent bibliographic identity and optionally exact article methods inventory, not scientific validation."}
    if not re.fullmatch(r"PMC\d+",pmc):return out
    try:
        raw,fs=q.download("https://www.ebi.ac.uk/europepmc/webservices/rest/"+pmc+"/fullTextXML",24*1024**2)
        article,ids=prev.pmc_article(raw,pmid,doi or None)
        # No full text exported; only section names and resource IDs.
        secs=[];access=set()
        for sec in article.findall(".//sec"):
            title=" ".join(sec.findtext("title","").split())
            if re.search(r"method|data avail|code avail|participant|cohort|study design|sample|source data",title,re.I):
                secs.append(title)
                access.update(re.findall(r"\b(?:GSE|GCST|PXD|PRJNA|E-MTAB-)\d+\b"," ".join(sec.itertext())))
        out.update(status="verified_methods_inventory",article_ids=ids,fulltext_source=fs,sections=secs,accessions=sorted(access))
    except (q.SourceUnavailable,b.Hold,ET.ParseError) as e:out["fulltext_status"]="HOLD";out["fulltext_reason"]=str(e)[:300]
    return out
def pair_input(a):
    f,ids,reader,head,src=q.matrix(a);n=len(ids)
    if a=="GSE39791":
        gpl="GPL10558";check(n==144,"144 arrays")
        titles=b.one(f,"!Sample_title",n);tissue=b.attr(f,"tissue",n);rows=[]
        for v,s in zip(titles,tissue):
            m=re.fullmatch(r"((?:KM|KU)_\d+)(T|N)",v);check(m and s in ("tumor","non-tumor") and (m[2]=="T")==(s=="tumor"),"author pair/tissue")
            rows.append((m[1],s=="tumor"))
        expected=72
    elif a=="GSE76427":
        gpl="GPL10558";check(n==167,"167 arrays")
        tissue=b.attr(f,"tissue",n);check(set(tissue)=={"primary hepatocellular carcinoma tumor","adjacent non-tumor liver tissue"},"tissue")
        rows=list(zip(b.attr(f,"patient id",n),[s=="primary hepatocellular carcinoma tumor" for s in tissue]));expected=52
    elif a=="GSE121248":
        gpl="GPL570";check(n==107,"107 arrays")
        tissue=b.attr(f,"tissue",n);check(set(tissue)=={"Tumor sample","Adjacent Normal sample"},"tissue")
        rows=list(zip(b.attr(f,"individual id",n),[s=="Tumor sample" for s in tissue]));expected=37
    elif a=="GSE64041":
        gpl="GPL6244";check(n==125,"125 arrays");rows=[]
        for v,s in zip(b.one(f,"!Sample_title",n),b.one(f,"!Sample_source_name_ch1",n)):
            if re.fullmatch(r"normal[1-5]",v):check(s=="normal liver biopsy","normal");continue_row=(None,None)
            else:
                m=re.fullmatch(r"patient (\d+) (non-tumor|tumor)",v);check(m and s==("tumor biopsy from hepatocellular carcinoma patient" if m[2]=="tumor" else "liver parenchyma biopsy from hepatocellular carcinoma patient"),"author pair")
                continue_row=(m[1],m[2]=="tumor")
            rows.append(continue_row)
        expected=60
    else:raise b.Hold("unreviewed paired cohort")
    check(set(b.one(f,"!Sample_platform_id",n))=={gpl},"platform")
    g=defaultdict(dict)
    for i,(d,s) in enumerate(rows):
        if d is None:continue
        check(bool(d) and s not in g[d],"duplicate donor/tissue");g[d][s]=i
    pairs=[(v[True],v[False]) for v in g.values() if set(v)=={True,False}]
    check(len(pairs)==expected,"exact paired denominator")
    return gpl,pairs,ids,reader,head,src
def hcc_modules(t):
    import numpy as np
    a=t["source"];gpl,pairs,ids,rr,h,src=pair_input(a)
    sets={"cholesterol_synthesis":["SQLE","HMGCR","HMGCS1","DHCR7"],"fatty_acid_synthesis":["ACACA","FASN","SCD","ACLY"]}
    genes=sum(sets.values(),[]);probes,ann=prev.annotate(gpl,genes);v,nrows=p.read_targets(rr,h,ids,probes)
    out={}
    for mode in ("all_probes_gene_median","probe_iqr_robust"):
        by=defaultdict(list);excluded=[]
        for key,g in probes.items():
            z=np.asarray(v[key],dtype=float);arr=np.asarray([[z[i],z[j]] for i,j in pairs])
            if mode=="all_probes_gene_median":
                scale=float(np.std(arr[:,1],ddof=1))
            else:scale=float(np.percentile(arr[:,1],75)-np.percentile(arr[:,1],25))
            if not np.isfinite(scale) or scale<=0:excluded.append(key);continue
            by[g].append((arr[:,0]-arr[:,1])/scale)
        gene={g:np.median(np.stack(z),axis=0) for g,z in by.items()}
        results=[]
        for label,gs in sets.items():
            if any(g not in gene for g in gs):
                results.append({"module":label,"status":"not_testable","missing":sorted(set(gs)-set(gene))});continue
            ds=np.mean(np.stack([gene[g] for g in gs]),axis=0).tolist()
            results.append({"module":label,"status":"tested","genes":gs,**p.stats_paired(ds)})
        for r,padj in zip(results,b.holm([x.get("sign_p",1) for x in results])):r["holm_two"]=padj
        out[mode]={"results":results,"excluded_zero_scale_probes":len(excluded)}
    return {"status":"analysis_complete","source":src,"annotation":ann,"pairs":len(pairs),"matrix_rows":nrows,"modules":out,"limits":"Exploratory fixed 4-gene module scores, equal gene weight, control SD or IQR scaling; paired sign tests, Holm2 separately per scale; not genome-wide enrichment, clinical performance, or causal evidence."}
def oral_cell(t):
    a="GSE103322";name=a+"_HNSCC_all_data.txt.gz"
    raw,src=q.download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE103nnn/"+a+"/suppl/"+name,110*1024**2)
    rr=csv.reader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(raw)),encoding="utf8"),delimiter="\t")
    h=next(rr);check(len(h)==5903 and len(set(h[1:]))==5902,"author cell columns")
    fields={}
    expected=["processed by Maxima enzyme","Lymph node","classified  as cancer cell","classified as non-cancer cells","non-cancer cell type"]
    for k in expected:
        row=next(rr);check(len(row)==len(h) and row[0]==k,"metadata schema");fields[k]=row[1:]
    for k in expected[:4]:check(set(fields[k])=={"0","1"},"binary field")
    targets={};seen=0
    for row in rr:
        check(len(row)==len(h),"row width");seen+=1;g=row[0].strip("'\"")
        if g in ("SPP1","CXCR4"):
            check(g not in targets,"duplicate target");v=[float(x) for x in row[1:]]
            check(all(math.isfinite(x) and x>=0 for x in v),"invalid processed expression");targets[g]=v
    check(set(targets)=={"SPP1","CXCR4"},"target genes")
    # Report only aggregates, and never infer participant from cell-name strings.
    groups=defaultdict(list)
    for i in range(5902):
        ca=fields[expected[2]][i];nc=fields[expected[3]][i]
        label="malignant" if ca=="1" and nc=="0" else fields[expected[4]][i] if ca=="0" and nc=="1" else "unclassified"
        if label not in ("malignant","Macrophage","T cell","Fibroblast","B cell","Endothelial"):continue
        site="node" if fields["Lymph node"][i]=="1" else "non_node"
        groups[(label,site)].append(i)
    out=[]
    for (label,site),idx in sorted(groups.items()):
        if len(idx)<20:continue
        row={"cell_class":label,"site":site,"cells":len(idx),"expression":{}}
        for g,v in targets.items():
            z=[v[i] for i in idx];row["expression"][g]={"mean":statistics.mean(z),"median":statistics.median(z),"fraction_positive":sum(x>0 for x in z)/len(z)}
        out.append(row)
    return {"status":"descriptive_analysis_complete","source":src,"cells":5902,"expression_rows":seen,"results":out,"limits":"Public author-processed Smart-seq2 expression only. Cell-class/site descriptive, not independent donors, no p-values or cell-level inferential testing; no raw data or individual identifiers exported."}
def female(t):
    a="GSE267512";f,ids,rr,head,meta=q.matrix(a);n=len(ids);check(n==57,"57 author samples")
    title=b.one(f,"!Sample_title",n);tr=b.attr(f,"treatment",n);sex=b.attr(f,"Sex",n);check(set(sex)=={"Female"},"female cohort")
    groups=defaultdict(dict);wanted=set()
    for v,c in zip(title,tr):
        m=re.fullmatch(r"([A-Z]+)(PRE|POST)",v)
        check(m and m[2]==c and c not in groups[m[1]],"author title/treatment match")
        groups[m[1]][c]=v;wanted.add(v)
    pairs=[z for z in groups.values() if set(z)=={"PRE","POST"}];check(len(pairs)>=20,"at least 20 paired author labels")
    raw,src=q.download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE267nnn/"+a+"/suppl/"+a+"_GeneCounts_RAW_DATA.csv.gz",12*1024**2)
    rr=csv.reader(io.StringIO(gzip.decompress(raw).decode("utf8-sig")),delimiter=",");h=next(rr)
    check(h[:2]==["ENSEMBL","SYMBOL"] and len(set(h))==len(h) and set(h[2:])==wanted,"exact expression/author sample join")
    panel=json.loads((ROOT/"batch003_panel.json").read_text(encoding="utf8"));targets={x["id"]:x["symbol"] for x in panel}
    by={};genes=set();libs=[0.]*len(wanted);frac=0
    for row in rr:
        check(len(row)==len(h),"matrix row width");gid=row[0].split(".")[0]
        check(bool(gid) and gid not in genes,"duplicate gene ID");genes.add(gid)
        vals=[float(x) for x in row[2:]];check(all(math.isfinite(x) and x>=0 for x in vals),"nonfinite counts")
        frac+=sum(x!=math.floor(x) for x in vals);libs=[x+y for x,y in zip(libs,vals)]
        if gid in targets:by[gid]=vals
    check(min(libs)>0,"nonpositive library")
    i={v:j for j,v in enumerate(h[2:])};out=[]
    for gid,g in targets.items():
        if gid not in by:out.append({"id":gid,"gene":g,"status":"missing"});continue
        v=by[gid];cpm={k:v[j]/libs[j]*1e6 for k,j in i.items()}
        sc=[]
        for pc in (.1,1.,2.):
            ds=[math.log2((cpm[z["POST"]]+pc)/(cpm[z["PRE"]]+pc)) for z in pairs]
            sc.append({"pseudocount":pc,**p.stats_paired(ds)})
        out.append({"id":gid,"gene":g,"status":"tested","scenarios":sc})
    for x,adj in zip(out,b.holm([z["scenarios"][1]["sign_p"] if z["status"]=="tested" else 1 for z in out])):x["holm_fixed24_pc1"]=adj
    return {"status":"analysis_complete","sources":[meta,src],"author_paired_labels":len(pairs),"excluded_unpaired_labels":len(groups)-len(pairs),"genes":len(genes),"fractional_values":frac,"results":out,"limits":"Author Kallisto-derived values, paired logCPM sign tests; no rounding or NB, no genetically mediated training response or verified subject identity beyond published pair labels."}
def ocular_composition(t):
    a="GSE313736";base="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE313nnn/"+a+"/suppl/"
    raw,src=q.download(base+a+"_HTMC_scRNA_cell_metadata.tsv.gz",16*1024**2)
    donorraw,ds=q.download(base+a+"_HTMC_scRNA_donor_metadata.tsv.gz",1024**2)
    dreader=csv.DictReader(io.StringIO(gzip.decompress(donorraw).decode("utf8")),delimiter="\t")
    check("donor_id_demuxlet" in dreader.fieldnames,"donor key")
    donors=set()
    for x in dreader:
        k=x["donor_id_demuxlet"];check(k and k not in donors,"unique author donor");donors.add(k)
    rr=csv.DictReader(io.StringIO(gzip.decompress(raw).decode("utf8")),delimiter="\t")
    need={"library_id","DEX Treatment","barcode","droplet_type","donor_id_demuxlet","celltypist_chen2025_fine","scpred_vanzyl2022"}
    check(need<=set(rr.fieldnames),"cell metadata schema")
    counts=defaultdict(Counter);seen=set();n=0
    for row in rr:
        n+=1;k=(row["library_id"],row["barcode"]);check(k not in seen,"duplicate library/barcode");seen.add(k)
        d=row["donor_id_demuxlet"];c=row["DEX Treatment"]
        check(row["droplet_type"]=="SNG" and c in ("dex","no-dex") and d in donors,"singlet and donor/treatment match")
        for col in ("celltypist_chen2025_fine","scpred_vanzyl2022"):counts[(d,c,col)][row[col]]+=1
    check(n==169398,"author cell total")
    results=[]
    for col,classes in [("celltypist_chen2025_fine",["BeamA","BeamB","JCT","Schlemm_Endothelium"]),("scpred_vanzyl2022",["TM_Fibro","Uveal_Fibro","Sclera_Fibro"])]:
        for th in (20,100,300):
            eligible=[d for d in donors if min(sum(counts[(d,c,col)].values()) for c in ("dex","no-dex"))>=th]
            out=[]
            for cl in classes:
                dif=[counts[(d,"dex",col)][cl]/sum(counts[(d,"dex",col)].values())-counts[(d,"no-dex",col)][cl]/sum(counts[(d,"no-dex",col)].values()) for d in eligible]
                out.append({"class":cl,"status":"tested",**p.stats_paired(dif)} if len(dif)>=5 else {"class":cl,"status":"insufficient_pairs"})
            for r,adj in zip(out,b.holm([x.get("sign_p",1) for x in out])):r["holm_within_annotation_threshold"]=adj
            results.append({"annotation":col,"min_cells_per_arm":th,"paired_donors":len(eligible),"results":out})
    return {"status":"analysis_complete","sources":[src,ds],"cells":n,"author_donor_keys":len(donors),"results":results,"limits":"Published demultiplexed metadata only, not genotype or expression. Paired donor compositional sensitivity; cell capture/culture and annotation shifts can influence proportions, no independent POAG replication."}
def ckd_design(t):
    a="GSE211785";name=a+"_scRNA-seq_snRNA-seq_snATAC-seq_metadata.txt.gz"
    raw,src=q.download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE211nnn/"+a+"/suppl/"+name,20*1024**2)
    rr=csv.DictReader(io.StringIO(gzip.decompress(raw).decode("utf8")),delimiter=",")
    need={"orig_ident","tech","group","group2","Cluster_Idents"};check(need<=set(rr.fieldnames),"source schema")
    cells=Counter();sample=defaultdict(set);n=0
    for r in rr:
        n+=1;mod=r["tech"];group=r["group"];cl=r["Cluster_Idents"];sid=r["orig_ident"]
        check(sid and group and mod and cl,"missing metadata")
        sample[sid].add((mod,group));cells[(mod,group,cl)]+=1
    check(n==338565,"cell total")
    out=[{"modality":m,"group":g,"cell_class":c,"cells":v} for (m,g,c),v in sorted(cells.items()) if c in ("PT_S1","PT_S2","PT_S3","iPT","Fibroblast_1")]
    return {"status":"design_qualification_complete","source":src,"cells":n,"orig_ident_labels":len(sample),"labels_with_multiple_modality_or_group":sum(len(v)>1 for v in sample.values()),"target_cell_inventory":out,"limits":"orig_ident is NOT verified donor. Group HKD/DKD distinct; modalities separated, no expression or patient inference. Do not use ATAC-seq for RNA analysis."}
def skin_archive(t):
    name="zzwang1030/skin_pQTL-v1.0.zip"
    raw,src=q.download("https://zenodo.org/api/records/21234831/files/"+urllib.parse.quote(name,safe="")+"/content",80*1024**2,"e6352f8ed30b2ad6a765fe8ecbaa636e","md5")
    out=[]
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        infos=z.infolist();check(len(infos)<=5000 and sum(i.file_size for i in infos)<800*1024**2,"archive bounds")
        for x in infos:
            if x.is_dir():continue
            if not re.search(r"protein|proteom|sample|feature|annotation|supp|readme",x.filename,re.I):continue
            d={"path":x.filename,"bytes":x.file_size}
            if x.file_size<=8*1024**2 and re.search(r"\.(txt|tsv|csv|md)$",x.filename,re.I):
                text=z.read(x).decode("utf8","replace")
                d["exact_token_counts"]={k:len(re.findall(r"(?<![A-Za-z0-9])"+re.escape(k)+r"(?![A-Za-z0-9])",text)) for k in ("GCC2","Q8IWJ2","ENSG00000135968")}
            out.append(d)
    return {"status":"source_qualified_only","source":src,"candidate_roster_files":out,"limits":"Static published archive roster inventory, no execution, no inference of assay absence from unsearched binaries, large or missing files."}
def metabolic_roster(t):
    import openpyxl
    raw,src=q.download("https://zenodo.org/api/records/21503247/files/"+urllib.parse.quote("Supplementary Tables.xlsx",safe="")+"/content",50*1024**2,"f6fa99840ed0a7bee08b5db067032be4","md5")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:check(sum(i.file_size for i in z.infolist())<500*1024**2,"xlsx bound")
    w=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    sh=w["ST2"];header=None;ix=None;targets={"IDUA","SULT1A1"};found=Counter();n=0
    for row in sh.iter_rows(values_only=True):
        z=[str(x or "").strip() for x in row]
        if header is None:
            if "Entrez Gene Name" in z and "UniProt" in z:header=z;ix=z.index("Entrez Gene Name")
            continue
        n+=1
        if z[ix] in targets:found[z[ix]]+=1
    w.close();check(header is not None and n>7000,"roster identity")
    return {"status":"source_qualified_only","source":src,"sheet":"ST2","roster_rows":n,"exact_gene_name_rows":{k:found[k] for k in sorted(targets)},"limits":"Two documented workflow anchor genes, not a frozen final shortlist. Exact roster string matching only; no MR, no pQTL direction, no disease/resilience validation."}
def summary(t):
    j=prior();topic=t["topic"];rows=[r for r in j["batch005"]["results"] if r["topic"]==topic]
    # Recompute reporting denominator and evidence tier; do not turn CI or paper counts into scientific success.
    accepted=[];unresolved=[]
    for r in rows:
        if r["status"]=="verified_methods_inventory":
            a=r.get("article_ids",{});p0=r.get("paper",{})
            if str(a.get("pmid"))!=str(p0.get("pmid")) or (p0.get("doi") and a.get("doi") and p0["doi"].lower()!=a["doi"].lower()):
                unresolved.append(r["task"]);continue
        if r["status"]=="paper_metadata_verified":unresolved.append(r["task"]);continue
        accepted.append({"task":r["task"],"status":r["status"]})
    return {"status":"aggregate_comparison_complete","results":accepted,"unresolved":unresolved,"denominator":len(rows),"limits":"Result readiness and identity audit, not paper-level novelty or scientific PASS."}
def quantify(t):
    j=prior();r={x["task"]:x for x in j["batch005"]["results"]};topic=t["topic"]
    if topic=="hcc":
        d=[r["hcc-lipid12-"+x] for x in ("basel","hbv","korea","singapore")];out=[]
        for g in prev.LIPID:
            z=[]
            for a in d:
                x=next(x for x in a["gene_summary"] if x["gene"]==g)
                z.append({"cohort":a["task"],"pairs":a["pairs"],"probes":x["probes"],"positive":x["positive_probes"],"negative":x["negative_probes"],"adjusted_lt_05":x["holm_lt_05"]})
            out.append({"gene":g,"results":z,"all_cohort_unanimous_positive":all(x["probes"]>0 and x["positive"]==x["probes"] for x in z),"all_cohort_unanimous_negative":all(x["probes"]>0 and x["negative"]==x["probes"] for x in z)})
        data=out
    elif topic=="muscle":
        z=r["muscle-mayo-resistance-fixed24"]["results"]
        data={"tested":sum(x["status"]=="tested" for x in z),"adjusted_significant":sum(x.get("holm_fixed24",1)<.05 for x in z),"positive_genes":[x["gene"] for x in z if x.get("mean",0)>0],"negative_genes":[x["gene"] for x in z if x.get("mean",0)<0],"limits":"No genotype response inference"}
    elif topic=="ocular":
        z=r["ocular-tgf-fixed13-sign-sensitivity"]["results"]
        data=[{"symbol":x["symbol"],"stable":x["direction_stable"],"same_as_dex":x["scenarios"][1]["mean"]*x["expected_sign"]>0,"holm":x["holm_fixed13_pc1"]} for x in z]
    elif topic=="oral":
        z=r["oral-margin-entrez-fix"]["results"]
        data=[{"gene":x["gene"],"pairs":x["n_pairs"],"positive":x["positive"],"negative":x["negative"],"holm":x["holm_two"]} for x in z]
    elif topic=="ckd":data=r["ckd-cross-evidence-v2"]
    elif topic=="skin":data=r["skin-cross-evidence-v2"]
    else:data=r["metabolic-ckb-workbook-schema"]["sheets"]
    return {"status":"aggregate_comparison_complete","topic_result":data,"limits":"Cross-source reporting or blocker quantification only; no pooled biological estimate, new MR, or scientific approval."}
HANDLERS={"epmc":epmc,"hcc_modules":hcc_modules,"oral_cell":oral_cell,"female":female,"ocular_composition":ocular_composition,"ckd_design":ckd_design,"skin_archive":skin_archive,"metabolic_roster":metabolic_roster,"summary":summary,"quantify":quantify,"geo_files":prev.geo_files}
def main():
    ts=reg()
    if sys.argv[1]=="plan":
        print(json.dumps({"include":[{"id":t["id"],"runtime":"stats" if t["kind"] in ("hcc_modules","female","ocular_composition") else "xlsx" if t["kind"]=="metabolic_roster" else "py"} for t in ts]},separators=(",",":")));return
    t=next(x for x in ts if x["id"]==sys.argv[1]);OUT.parent.mkdir(exist_ok=True)
    base={"task":t["id"],"topic":t["topic"],"kind":t["kind"],"task_sha256":q.digest(t),"scientific_status":"HOLD"}
    def save(x):OUT.write_text(json.dumps({**x,**base},indent=2,allow_nan=False)+"\n",encoding="utf8")
    save({"status":"started"})
    try:save(HANDLERS[t["kind"]](t))
    except (b.Hold,q.SourceUnavailable) as e:save({"status":"blocked","reason":str(e)[:500]})
    except Exception as e:save({"status":"failed","reason":type(e).__name__+": "+str(e)[:400]});raise
if __name__=="__main__":main()

