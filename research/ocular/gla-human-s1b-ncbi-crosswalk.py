#!/usr/bin/env python3
"""Alternative NCBI Eutils route for exact PRJNA729873 run -> S1b donor/treatment metadata."""
import csv, hashlib, io, json, pathlib, re, urllib.parse, urllib.request, xml.etree.ElementTree as ET
OUT=pathlib.Path("evidence_ncbi"); OUT.mkdir(parents=True,exist_ok=True)
CODES={"OCHD18-39":"R","OCHD18-53":"R","OCHD19-03":"R","OCHD19-04":"R",
       "OCHD18-29":"NR","OCHD18-52":"NR","OCHD18-56":"NR","OCHD19-02":"NR"}
def fetch(url,cap):
    req=urllib.request.Request(url,headers={"User-Agent":"MASTER-DEGREE-public-metadata-audit/1.0","Accept-Encoding":"identity"})
    with urllib.request.urlopen(req,timeout=60) as f: b=f.read(cap+1)
    if not b or len(b)>cap: raise ValueError("empty or over-cap response")
    return b
def sha(b): return hashlib.sha256(b).hexdigest()
r={"bioproject":"PRJNA729873","source":"NCBI Eutils SRA","supplement_table":"PMC9140469 Supplementary Table S1b",
   "explicit_donor_groups":CODES,"scientific_status":"HOLD","technical_status":"HOLD"}
try:
    q=urllib.parse.urlencode({"db":"sra","term":"PRJNA729873[BioProject]","retmax":"100","retmode":"xml"})
    search=fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"+q,1_000_000)
    (OUT/"esearch.xml").write_bytes(search)
    root=ET.fromstring(search)
    ids=[x.text for x in root.findall(".//IdList/Id") if x.text]
    r["esearch_sha256"]=sha(search);r["sra_uid_count"]=len(ids)
    if len(ids)!=16: raise ValueError("expected 16 SRA experiment UIDs; observed "+str(len(ids)))
    q=urllib.parse.urlencode({"db":"sra","id":",".join(ids),"retmode":"xml"})
    xml=fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"+q,12_000_000)
    (OUT/"efetch.xml").write_bytes(xml)
    r["efetch_sha256"]=sha(xml)
    root=ET.fromstring(xml)
    packages=root.findall(".//EXPERIMENT_PACKAGE")
    if len(packages)!=16: raise ValueError("expected 16 EXPERIMENT_PACKAGE records; observed "+str(len(packages)))
    rows=[]
    for pkg in packages:
        exp=pkg.find(".//EXPERIMENT")
        sample=pkg.find(".//SAMPLE")
        runs=pkg.findall(".//RUN_SET/RUN")
        if exp is None or sample is None or len(runs)!=1:
            rows.append({"status":"HOLD_XML_SCHEMA_OR_RUN_CARDINALITY","run_count":len(runs)})
            continue
        attrs={}
        for a in sample.findall(".//SAMPLE_ATTRIBUTE"):
            tag=(a.findtext("TAG") or "").strip(); val=(a.findtext("VALUE") or "").strip()
            if tag: attrs[tag]=val
        exp_attrs={}
        for a in exp.findall(".//EXPERIMENT_ATTRIBUTE"):
            tag=(a.findtext("TAG") or "").strip(); val=(a.findtext("VALUE") or "").strip()
            if tag: exp_attrs[tag]=val
        title=sample.findtext("TITLE") or ""
        alias=sample.attrib.get("alias","")
        libname=exp.findtext(".//LIBRARY_NAME") or ""
        exptitle=exp.findtext("TITLE") or ""
        texts=[title,alias,libname,exptitle,*attrs.keys(),*attrs.values(),*exp_attrs.keys(),*exp_attrs.values()]
        joined=" | ".join(x for x in texts if x)
        hits=sorted(c for c in CODES if c in joined)
        donor=hits[0] if len(hits)==1 else ""
        has_dex=bool(re.search(r"\bDEX\b|dexamethasone",joined,re.I))
        has_eth=bool(re.search(r"\bETH\b|ethanol|vehicle",joined,re.I))
        treatment=("DEX" if has_dex else "ETH") if has_dex ^ has_eth else ""
        run=runs[0].attrib.get("accession","")
        rows.append({
            "run_accession":run,"experiment_accession":exp.attrib.get("accession",""),
            "sample_accession":sample.attrib.get("accession",""),
            "sample_alias":alias,"sample_title":title,"experiment_title":exptitle,
            "library_name":libname,"explicit_donor_code":donor,
            "responder_group":CODES.get(donor,""),"treatment":treatment,
            "donor_code_hits":";".join(hits),
            "status":"PASS_EXPLICIT_DONOR_AND_TREATMENT" if donor and treatment else
                     "HOLD_TREATMENT_NOT_UNIQUE" if donor else "HOLD_DONOR_CODE_NOT_EXPLICIT"
        })
    rows.sort(key=lambda x:x.get("run_accession",""))
    fields=["run_accession","experiment_accession","sample_accession","sample_alias","sample_title","experiment_title","library_name","explicit_donor_code","responder_group","treatment","donor_code_hits","status"]
    with (OUT/"donor_run_crosswalk.tsv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t",extrasaction="ignore");w.writeheader();w.writerows(rows)
    counts={}
    for code,group in CODES.items():
        rr=[x for x in rows if x.get("explicit_donor_code")==code]
        counts[code]={"group":group,"records":len(rr),"treatments":sorted(x.get("treatment","") for x in rr if x.get("treatment"))}
    r.update({"package_count":len(packages),"run_count":len({x.get("run_accession") for x in rows if x.get("run_accession")}),
              "crosswalk_rows":rows,"per_strain":counts})
    complete=(len(rows)==16 and len({x.get("run_accession") for x in rows})==16 and
              all(counts[c]["records"]==2 and counts[c]["treatments"]==["DEX","ETH"] for c in CODES))
    r["technical_status"]="TECHNICAL_PASS_COMPLETE_EXPLICIT_S1B_CROSSWALK" if complete else "TECHNICAL_HOLD_INCOMPLETE_EXPLICIT_S1B_CROSSWALK"
except Exception as e:
    r["error"]=type(e).__name__+": "+str(e)
    r["technical_status"]="HOLD_NCBI_EUTILS_METADATA"
(OUT/"result.json").write_text(json.dumps(r,indent=2)+"\n")
print(json.dumps({"technical_status":r["technical_status"],"sra_uid_count":r.get("sra_uid_count"),
                  "package_count":r.get("package_count"),"run_count":r.get("run_count"),
                  "per_strain":r.get("per_strain"),"error":r.get("error")},indent=2))
