"""Registry-driven Master Degree Batch 003. Public sources; aggregate receipts only."""
import csv,gzip,hashlib,io,json,math,re,statistics,subprocess,sys,urllib.parse,urllib.request,xml.etree.ElementTree as ET
from collections import Counter,defaultdict
from pathlib import Path
import batch002 as b
ROOT=Path(__file__).resolve().parent
REG=ROOT/"batch003_registry.json"
OUT=Path("results/result.json")
def check(ok,msg):b.require(ok,msg)
def digest(t):return hashlib.sha256(json.dumps(t,sort_keys=True,separators=(",",":")).encode()).hexdigest()
def reg():
    x=json.loads(REG.read_text(encoding="utf-8-sig"));ids=[t["id"] for t in x]
    assert 0<len(x)<=64 and len(set(ids))==len(ids)
    assert all(re.fullmatch(r"[a-z0-9-]+",i) for i in ids)
    assert all(t["topic"] in {"hcc","ocular","ckd","oral","muscle","skin","metabolic"} and t["kind"] in HANDLERS for t in x)
    return x
HOSTS={"ftp.ncbi.nlm.nih.gov","www.ncbi.nlm.nih.gov","www.ebi.ac.uk","zenodo.org","eutils.ncbi.nlm.nih.gov"}
def download(u,cap,expected=None,algo="sha256"):
    req=urllib.request.Request(u,headers={"User-Agent":"MasterDegreeResearch/3.0"})
    with urllib.request.urlopen(req,timeout=60) as r:
        check(urllib.parse.urlsplit(r.geturl()).hostname in HOSTS,"unreviewed redirect")
        h=r.headers.get("Content-Length");check(not h or int(h)<=cap,"download size bound")
        raw=r.read(cap+1)
    check(0<len(raw)<=cap,"download bound")
    if expected:check(hashlib.new(algo,raw).hexdigest()==expected,"published or pinned hash mismatch")
    return raw,{"url":u,"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest()}
def gzdata(acc,folder,name,cap=100*1024**2,sha=None):
    u=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/{folder}/{name}"
    raw,src=download(u,cap,sha);return gzip.decompress(raw),src
def matrix(acc):
    data,src=gzdata(acc,"matrix",acc+"_series_matrix.txt.gz")
    f=io.StringIO(data.decode("utf-8"));fields=b.header(f)
    ids=fields["!Sample_geo_accession"][0]
    check(len(ids)==len(set(ids)) and all(re.fullmatch(r"GSM\d+",x) for x in ids),"unique author GSM")
    r=csv.reader(f,delimiter="\t");head=next(r,None)
    return fields,ids,r,head,src
def stats_paired(d):
    from scipy import stats
    n=len(d);check(n>=3,"too few pairs")
    m=statistics.mean(d);se=statistics.stdev(d)/math.sqrt(n);q=float(stats.t.ppf(.975,n-1))
    pos=sum(x>0 for x in d);neg=sum(x<0 for x in d)
    p=float(stats.binomtest(pos,pos+neg,.5).pvalue) if pos+neg else 1.
    return {"n_pairs":n,"mean":m,"ci95":[m-q*se,m+q*se],"median":statistics.median(d),"positive":pos,"negative":neg,"sign_p":p}
def annotate(gpl,genes):
    n=int(gpl[3:]);bucket="GPL"+(str(n//1000) if n>=1000 else "")+"nnn"
    u=f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{bucket}/{gpl}/annot/{gpl}.annot.gz"
    raw,src=download(u,32*1024**2)
    expected={"GPL6244":"99ee70f87e02c75ff1c8dc57b6c40c0482c7ef2760e004301315ac34344ac6dc","GPL96":"88e0b22362bac779eb220b3b185c80faa6510a92b9358eaad159a561ab4351c4"}
    check(src["sha256"]==expected[gpl],"annotation changed")
    f=io.StringIO(gzip.decompress(raw).decode("utf-8"))
    for l in f:
        if l.startswith("ID\t"):break
    else:raise b.Hold("annotation header missing")
    reader=csv.DictReader(f,fieldnames=l.rstrip("\r\n").split("\t"),delimiter="\t");out={}
    for x in reader:
        s=x.get("Gene symbol","")
        if s in genes:
            check(x["ID"] not in out,"duplicate probe")
            out[x["ID"]]=s
    check(all(g in out.values() for g in genes),"missing exact symbol in platform")
    return out,src
def read_targets(reader,head,ids,probes):
    check(head and head[0]=="ID_REF" and head[1:]==ids,"series matrix exact column mismatch")
    found={};end=False;rows=0
    for r in reader:
        if r and r[0]=="!series_matrix_table_end":end=True;break
        check(len(r)==len(ids)+1,"matrix width");rows+=1
        if r[0] in probes:
            check(r[0] not in found,"duplicate target probe")
            try:v=list(map(float,r[1:]))
            except ValueError:raise b.Hold("target contains missing/non-numeric expression")
            check(all(math.isfinite(x) for x in v),"nonfinite target");found[r[0]]=v
    check(end and set(found)==set(probes),"target or matrix boundary missing")
    return found,rows
def array(t):
    from scipy import stats
    acc=t["source"];gpl=t["aux"]
    f,ids,r,head,src=matrix(acc);n=len(ids)
    title=b.one(f,"!Sample_title",n);source=b.one(f,"!Sample_source_name_ch1",n);check(set(b.one(f,"!Sample_platform_id",n))=={gpl},"platform mismatch")
    genes=["SQLE","ACACA"] if acc=="GSE64041" else ["SPP1","CXCR4"]
    probe,ann=annotate(gpl,genes);v,rows=read_targets(r,head,ids,probe)
    out=[]
    if acc=="GSE64041":
        check(n==125,"125 arrays expected");d=defaultdict(dict)
        for i,(a,s) in enumerate(zip(title,source)):
            if re.fullmatch(r"normal[1-5]",a):
                check(s=="normal liver biopsy","normal source mismatch");continue
            m=re.fullmatch(r"patient (\d+) (non-tumor|tumor)",a)
            check(m and s==("tumor biopsy from hepatocellular carcinoma patient" if m[2]=="tumor" else "liver parenchyma biopsy from hepatocellular carcinoma patient"),"pair title/source mismatch")
            check(m[2] not in d[m[1]],"duplicate paired tissue");d[m[1]][m[2]]=i
        check(len(d)==60 and all(set(x)=={"tumor","non-tumor"} for x in d.values()),"exact 60 pairs")
        for k,g in probe.items():out.append({"gene":g,"probe":k,**stats_paired([v[k][x["tumor"]]-v[k][x["non-tumor"]] for x in d.values()])})
        for x,p in zip(out,b.holm([x["sign_p"] for x in out])):x["holm_all_probes"]=p
        return {"status":"analysis_complete","source":src,"annotation":ann,"rows":rows,"pairs":60,"results":out,"limits":"Independent Basel biopsy series versus TIGER-LC source; cohort overlap not individually certified. Author RMA scale. No causal claim."}
    check(n==27,"27 arrays expected")
    ds=[x for x in f["!Sample_description"] if len(x)==n and all("pathological N stage" in z for z in x)]
    check(len(ds)==1,"pathology description not unique")
    arms=defaultdict(list);seen=set();allprimary=0;excluded=0
    for i,(a,s,desc) in enumerate(zip(title,source,ds[0])):
        m=re.fullmatch(r"(\d+)T",a)
        if not m:continue
        check(s==f"primary carcinoma from patient {m[1]}" and m[1] not in seen,"primary author donor mismatch");seen.add(m[1]);allprimary+=1
        # Site gate fixed before outcome: exclude mixed tonsil and larynx, retain literal oral sites.
        site=desc.split(",")[1].strip() if len(desc.split(","))>=3 else ""
        if site.lower() not in {"tongue","mandible","gingiva","fom","fom/buccal"}:excluded+=1;continue
        q=re.search(r"pathological N stage = ([0-9]+[a-z]?)",desc);check(q,"pathological N absent")
        arms["N0" if q[1]=="0" else "Nplus"].append(i)
    check(allprimary==22 and min(map(len,arms.values()))>=4 and set(arms)=={"N0","Nplus"},"insufficient eligible primary patients")
    # GEO values are scaled signal, not log2; use nonparametric ranks and log2(signal+1) descriptive only.
    for k,g in probe.items():
        a=[v[k][i] for i in arms["Nplus"]];c=[v[k][i] for i in arms["N0"]]
        check(min(a+c)>=0,"negative scaled signal")
        u=stats.mannwhitneyu(a,c,alternative="two-sided")
        out.append({"gene":g,"probe":k,"n_Nplus":len(a),"n_N0":len(c),"median_Nplus":statistics.median(a),"median_N0":statistics.median(c),"mean_log2_signal_plus1_delta":statistics.mean(map(lambda x:math.log2(x+1),a))-statistics.mean(map(lambda x:math.log2(x+1),c)),"rank_p":float(u.pvalue)})
    for x,p in zip(out,b.holm([x["rank_p"] for x in out])):x["holm_all_probes"]=p
    return {"status":"analysis_complete","source":src,"annotation":ann,"rows":rows,"primary_candidates":allprimary,"excluded_site":excluded,"group_sizes":{k:len(vv) for k,vv in arms.items()},"results":out,"limits":"Small independent bulk source; site-restricted, unadjusted; no immune-cell-specific claim. Probe family multiplicity controlled."}
def geo(t):
    acc=t["source"];u=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/matrix/{acc}_series_matrix.txt.gz"
    fields=defaultdict(list);h=hashlib.sha256();nb=0
    with urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"MasterDegreeResearch/3.0"}),timeout=60) as response:
        check(urllib.parse.urlsplit(response.geturl()).hostname=="ftp.ncbi.nlm.nih.gov","unreviewed redirect")
        with gzip.GzipFile(fileobj=response) as z:
            for line in z:
                nb+=len(line);check(nb<=20*1024**2,"metadata header exceeds cap");h.update(line)
                l=line.decode("utf-8","replace")
                if l.startswith("!series_matrix_table_begin"):break
                if l.startswith(("!Sample_","!Series_")):
                    r=next(csv.reader([l],delimiter="\\t"));fields[r[0]].append(r[1:])
            else:raise b.Hold("series metadata end absent")
    ids=fields["!Sample_geo_accession"][0];n=len(ids)
    check(n>0 and len(set(ids))==n,"sample identity")
    attr=Counter();groups=Counter();modal=Counter();proc=Counter()
    for row in fields["!Sample_characteristics_ch1"]:
        for v in row:
            key,sep,val=v.partition(": ");attr[key]+=1
            if key.lower() in {"disease","disease state","tissue","condition","diagnosis","sample type"} and sep:groups[(key,val)]+=1
    title=b.one(fields,"!Sample_title",n)
    dis=[row for row in fields["!Sample_characteristics_ch1"] if len(row)==n and all(v.startswith("disease: ") for v in row)]
    for i,v in enumerate(title):
        mode="snRNAseq" if "snrnaseq" in v.lower() else "scRNAseq" if "scrnaseq" in v.lower() else "snATACseq" if "atac" in v.lower() else "other"
        modal[(mode,dis[0][i][9:] if len(dis)==1 else "unspecified")]+=1
    for row in fields["!Sample_data_processing"]:
        for p in row:
            for term in ("SoupX","raw count","RMA","Cell Ranger","normalized","ambient RNA"):
                if term.lower() in p.lower():proc[term]+=1
    src={"url":u,"decompressed_header_bytes":nb,"header_sha256":h.hexdigest(),"scope":"header_only_not_full_gzip_crc"}
    return {"status":"source_qualified_only","source":src,"samples":n,"attribute_field_counts":dict(attr),"group_counts":[{"key":k,"value":v,"n":n} for (k,v),n in groups.items()],"modality_disease_counts":[{"mode":k,"disease":v,"n":n} for (k,v),n in modal.items()],"processing_mentions":dict(proc),"limits":"GSM/library inventory not donor certification; no clinical association or expression analysis; no patient-level records exported."}
def literature(t):
    # One bounded search per research question, bibliographic records and author abstract design signals only.
    query=t["source"];q=urllib.parse.urlencode({"query":query,"format":"json","pageSize":25,"resultType":"core","sort":"RELEVANCE"})
    raw,src=download("https://www.ebi.ac.uk/europepmc/webservices/rest/search?"+q,8*1024**2)
    j=json.loads(raw);records=[]
    for x in j.get("resultList",{}).get("result",[]):
        txt=x.get("abstractText","") or ""
        signals=[k for k in ("paired","donor","cohort","replication","single-cell","pseudobulk","proteomics","RNA-seq","validation","longitudinal","randomized") if k.lower() in txt.lower()]
        records.append({"pmid":x.get("pmid"),"pmcid":x.get("pmcid"),"doi":x.get("doi"),"title":x.get("title"),"year":x.get("pubYear"),"journal":x.get("journalTitle"),"open_access":x.get("isOpenAccess"),"design_terms":signals,"geo_accessions":sorted(set(re.findall(r"\bGSE\d+\b",txt)))})
    return {"status":"literature_search_complete","source":src,"hit_count":j.get("hitCount"),"records":records,"limits":"Search candidates only, not full-text adjudication or proof of novelty. Search truncated to 25."}
def fulltext(t):
    a=t["source"];u=f"https://www.ebi.ac.uk/europepmc/webservices/rest/{a}/fullTextXML"
    raw,src=download(u,16*1024**2);root=ET.fromstring(raw)
    ids=[(x.get("pub-id-type"),x.text) for x in root.findall(".//article-id")]
    sections=[];links=set();access=set();terms=Counter()
    for s in root.findall(".//sec"):
        title=" ".join(s.findtext("title","").split())
        if not re.search(r"data avail|code avail|method|cohort|participant|sample|study design|source data",title,re.I):continue
        text=" ".join(s.itertext());sections.append({"title":title,"characters":len(text)})
        for x in s.iter():
            for k,v in x.attrib.items():
                if k.endswith("href") and v.startswith(("https://","http://")):links.add(v)
        access.update(re.findall(r"\b(?:GSE|GCST|PXD|PRJNA|E-MTAB-)\d+\b",text))
        for term in ("donor","paired","UK Biobank","China Kadoorie","FinnGen","summary statistics","controlled access","genotype","publicly available","pseudobulk"):
            terms[term]+=text.lower().count(term.lower())
    return {"status":"source_methods_inventory","source":src,"article_ids":ids,"review_sections":sections,"public_links":sorted(links)[:80],"accessions":sorted(access),"method_term_counts":dict(terms),"limits":"Machine-extracted availability/method headings and links; access and scientific suitability not established."}
def zenodo(t):
    name=t["source"];u="https://zenodo.org/api/records/19638349/files/"+urllib.parse.quote(name,safe="")+"/content"
    raw,src=download(u,100*1024**2,t["aux"],"md5")
    # Exact verified UniProt/Ensembl identity, not fuzzy symbol guessing.
    isprotein="pQTL" in name
    targets={"Q8IWJ2"} if isprotein else {"ENSG00000135968","GCC2"}
    reader=csv.DictReader(io.StringIO(raw.decode("utf-8-sig")),delimiter="\t")
    check(reader.fieldnames and "gene_id" in reader.fieldnames,"unknown gene id field")
    rows=0;coverage=0;valid=0;minp=None;ids=set();missing=0;variant_pattern=Counter()
    for x in reader:
        rows+=1
        check(None not in x,"malformed row width")
        gid=x.get("gene_id","");gid_base=gid.split(".")[0] if re.fullmatch(r"ENSG\d+\.\d+",gid) else gid
        if gid_base not in targets:continue
        coverage+=1;ids.add(gid)
        try:
            p=float(x["pval_nominal"]);se=float(x["slope_se"]);effect=float(x["slope"])
            if not(math.isfinite(p) and 0<=p<=1 and math.isfinite(se) and se>0 and math.isfinite(effect)):raise ValueError()
            valid+=1;minp=p if minp is None else min(minp,p)
        except (KeyError,TypeError,ValueError):missing+=1
        variant_pattern["explicit_chr_pos_ref_alt" if re.fullmatch(r"(?:chr)?[0-9XY]+:\d+:[ACGT]+:[ACGT]+",x.get("variant_id","")) else "other"]+=1
    return {"status":"summary_coverage_complete","source":src,"publisher_md5":t["aux"],"header":reader.fieldnames,"rows":rows,"fixed_target_exact_rows":coverage,"target_ids":sorted(ids),"finite_effect_se_p":valid,"invalid_or_missing":missing,"min_nominal_p_descriptive":minp,"variant_format_counts":dict(variant_pattern),"limits":"Public summary file scope not established as exhaustive cis testing. Missing not null, nominal p not significance; no MR, no allele alignment."}
def tgf(t):
    acc=t["source"];d,src=gzdata(acc,"suppl",acc+"_raw_counts.csv.gz",10*1024**2);md,ms=gzdata(acc,"suppl",acc+"_sample_metadata.csv.gz",1024**2)
    meta=list(csv.DictReader(io.StringIO(md.decode()),delimiter=";"))
    check(len(meta)==15 and {x["condition"] for x in meta}=={"CTL","TGF"},"author metadata gate")
    group=defaultdict(dict)
    for x in meta:
        check(x["condition"] not in group[x["replicate"]],"duplicate author block");group[x["replicate"]][x["condition"]]=x["sample_id"]
    pair=[z for z in group.values() if set(z)=={"CTL","TGF"}]
    check(len(pair)==7 and len(group)==8,"seven complete replicate blocks")
    r=csv.reader(io.StringIO(d.decode()),delimiter=";");hdr=next(r)
    check(hdr[0]=="gene_id" and len(set(hdr))==16 and set(hdr[1:])=={x["sample_id"] for x in meta},"exact metadata count join")
    panel=json.loads((ROOT/"batch002_fixed.json").read_text())["ocular"];targets={x["gene_id"]:x for x in panel};found={};tot=[0]*15;seen=set()
    for row in r:
        check(len(row)==16 and row[0] not in seen,"matrix ID/width");seen.add(row[0])
        v=[int(x) for x in row[1:]];check(all(x>=0 for x in v),"negative counts");tot=[a+b for a,b in zip(tot,v)]
        if row[0] in targets:found[row[0]]=v
    check(min(tot)>0,"zero library")
    out=[]
    for g in panel:
        if g["gene_id"] not in found:out.append({**g,"status":"missing"});continue
        v=found[g["gene_id"]];cpm={k:x/tot[i]*1e6 for i,(k,x) in enumerate(zip(hdr[1:],v))}
        ds=[math.log2((cpm[z["TGF"]]+1)/(cpm[z["CTL"]]+1)) for z in pair]
        loo=[statistics.mean(ds[:i]+ds[i+1:]) for i in range(7)]
        out.append({**g,"mean_delta":statistics.mean(ds),"matching_blocks":sum(x*g["expected_sign"]>0 for x in ds),"loo_range":[min(loo),max(loo)]})
    return {"status":"analysis_complete","sources":[src,ms],"genes":len(seen),"complete_author_blocks":7,"results":out,"limits":"TGF-beta2 cross-perturbation, not DEX replication. Author replicate labels not certified donors; CPM descriptive only; no p-values."}
def hcc_robust(t):
    from scipy import stats
    import numpy as np
    acc=t["source"];f,ids,r,head,src=matrix(acc);check(src["sha256"]=="e448ab8003e707e75f90b0922374f500c95e1b900d5ad6e70e6ecbd9d9ad9045","prior source changed")
    disease=b.attr(f,"disease state",304);tissue=b.attr(f,"tissue",304);donor=b.attr(f,"individual",304)
    probes={"TC08000729.hg.1":"SQLE","TC17001406.hg.1":"ACACA","TC17002601.hg.1":"ACACA"}
    v,n=read_targets(r,head,ids,probes)
    groups=defaultdict(list)
    for i,(d,k,s) in enumerate(zip(donor,disease,tissue)):groups[d].append((k,s,i))
    hc="Hepatocellular carcinoma (HCC)";cc="Cholangiocarcinoma (CCA)";pairs=defaultdict(list)
    for z in groups.values():
        if len(z)==2 and z[0][0]==z[1][0] and {x[1] for x in z}=={"Liver Tumor Tissue","Liver Non-Tumor Tissue"}:
            m={x[1]:x[2] for x in z};pairs[z[0][0]].append((m["Liver Tumor Tissue"],m["Liver Non-Tumor Tissue"]))
    check(len(pairs[hc])==58 and len(pairs[cc])==91,"frozen pairs")
    out=[];rng=np.random.default_rng(20261207)
    for p,g in probes.items():
        a=np.array([v[p][i]-v[p][j] for i,j in pairs[hc]]);c=np.array([v[p][i]-v[p][j] for i,j in pairs[cc]])
        boot=np.median(rng.choice(a,(5000,len(a)),replace=True),axis=1)-np.median(rng.choice(c,(5000,len(c)),replace=True),axis=1)
        u=stats.mannwhitneyu(a,c,alternative="two-sided")
        out.append({"gene":g,"probe":p,"median_delta_difference":float(np.median(a)-np.median(c)),"bootstrap_median_ci95":np.quantile(boot,[.025,.975]).tolist(),"rank_p":float(u.pvalue),"probability_superiority":float(u.statistic/(len(a)*len(c)))})
    for x,p in zip(out,b.holm([x["rank_p"] for x in out])):x["holm_three"]=p
    return {"status":"analysis_complete","source":src,"hcc_pairs":58,"cca_pairs":91,"results":out,"limits":"Robust sensitivity, same source as Batch002, not independent replication. Bootstrap fixed seed, 5000 resamples."}
def author_deg(t):
    acc=t["source"];d,src=gzdata(acc,"suppl",acc+"_DEG_RES_Post_vs_Pre.txt.gz",10*1024**2)
    s=d.decode("utf-8-sig");r=csv.reader(io.StringIO(s),delimiter="\t");header=next(r)
    panel=json.loads((ROOT/"batch003_panel.json").read_text())
    wanted={x["id"] for x in panel}|{x["symbol"] for x in panel}
    hits=defaultdict(int);n=0
    for row in r:
        n+=1
        if len(row)!=len(header) and len(row)!=len(header)+1:continue
        # Exact token membership, no inferred header or estimates.
        for cell in row:
            if cell in wanted:hits[cell]+=1
    return {"status":"author_result_coverage","source":src,"header":header,"rows":n,"exact_panel_token_counts":dict(hits),"limits":"Author DEG table coverage only; row schema/effect columns need reviewed mapping; no genetic or quantitative effect replication."}
def delegated(t):
    # Child scripts write aggregate result.json. Child task hashes are attached only on return.
    subprocess.run([sys.executable,str(ROOT/"batch003_count_driver.py"),t["kind"]],check=True)
    return json.loads(OUT.read_text())
HANDLERS={"array":array,"geo":geo,"literature":literature,"fulltext":fulltext,"zenodo":zenodo,"tgf":tgf,"hcc_robust":hcc_robust,"author_deg":author_deg,"muscle_panel":delegated,"ckd_desc":delegated}
def main():
    tasks=reg()
    if sys.argv[1]=="plan":
        print(json.dumps({"include":[{"id":t["id"],"runtime":"r" if t["kind"] in {"muscle_panel","ckd_desc"} else "py"} for t in tasks]},separators=(",",":")));return
    t=next(x for x in tasks if x["id"]==sys.argv[1])
    OUT.parent.mkdir(exist_ok=True);b.TMP.mkdir(exist_ok=True)
    base={"task":t["id"],"topic":t["topic"],"kind":t["kind"],"task_sha256":digest(t),"scientific_status":"HOLD"}
    def save(o):OUT.write_text(json.dumps({**o,**base},indent=2,allow_nan=False)+"\n",encoding="utf-8")
    save({"status":"started"})
    try:
        result=HANDLERS[t["kind"]](t);save(result)
    except b.Hold as e:save({"status":"blocked","reason":str(e)})
    except Exception as e:
        old=json.loads(OUT.read_text()) if OUT.exists() else {}
        save({**old,"status":"failed","reason":type(e).__name__+": "+str(e)[:300]});raise
if __name__=="__main__":main()

