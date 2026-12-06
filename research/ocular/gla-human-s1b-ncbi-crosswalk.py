#!/usr/bin/env python3
"""Exact NCBI SRA Run -> Supplementary Table S1b donor/treatment crosswalk.

The S1b donor codes carry an OCHD prefix; NCBI submitter aliases use the exact
numeric suffix plus treatment (e.g. 18-39DEX). Only that literal, documented
prefix-format difference is normalized. Numeric donor IDs are never changed.
"""
import csv, hashlib, io, json, pathlib, re, urllib.parse, urllib.request, xml.etree.ElementTree as ET
OUT=pathlib.Path("evidence_ncbi"); OUT.mkdir(parents=True,exist_ok=True)
S1B={"18-39":("OCHD18-39","R"),"18-53":("OCHD18-53","R"),"19-03":("OCHD19-03","R"),"19-04":("OCHD19-04","R"),
     "18-29":("OCHD18-29","NR"),"18-52":("OCHD18-52","NR"),"18-56":("OCHD18-56","NR"),"19-02":("OCHD19-02","NR")}
def fetch(url,cap):
    req=urllib.request.Request(url,headers={"User-Agent":"MASTER-DEGREE-public-metadata-audit/1.0","Accept-Encoding":"identity"})
    with urllib.request.urlopen(req,timeout=60) as f: b=f.read(cap+1)
    if not b or len(b)>cap: raise ValueError("empty or over-cap response")
    return b
def sha(b): return hashlib.sha256(b).hexdigest()
r={"bioproject":"PRJNA729873","source":"NCBI Eutils SRA","paper_doi":"10.3390/genes13050882",
   "supplement_tables":["S1a","S1b"],"s1b_expected_donors":{v[0]:v[1] for v in S1B.values()},
   "scientific_status":"HOLD","technical_status":"HOLD"}
try:
    q=urllib.parse.urlencode({"db":"sra","term":"PRJNA729873[BioProject]","retmax":"100","retmode":"xml"})
    search=fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"+q,1_000_000)
    root=ET.fromstring(search)
    ids=[x.text for x in root.findall(".//IdList/Id") if x.text]
    r["esearch_sha256"]=sha(search);r["sra_uid_count"]=len(ids)
    if len(ids)!=16: raise ValueError("expected 16 SRA experiment UIDs; observed "+str(len(ids)))
    q=urllib.parse.urlencode({"db":"sra","id":",".join(ids),"retmode":"xml"})
    xml=fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"+q,12_000_000)
    r["efetch_sha256"]=sha(xml)
    root=ET.fromstring(xml)
    packages=root.findall(".//EXPERIMENT_PACKAGE")
    if len(packages)!=16: raise ValueError("expected 16 EXPERIMENT_PACKAGE records; observed "+str(len(packages)))
    rows=[]
    for pkg in packages:
        exp=pkg.find("./EXPERIMENT"); sample=pkg.find("./SAMPLE"); runs=pkg.findall(".//RUN_SET/RUN")
        if exp is None or sample is None or len(runs)!=1:
            rows.append({"status":"HOLD_XML_SCHEMA_OR_RUN_CARDINALITY","run_count":len(runs)}); continue
        attrs={}
        for a in sample.findall(".//SAMPLE_ATTRIBUTE"):
            tag=(a.findtext("TAG") or "").strip().lower(); val=(a.findtext("VALUE") or "").strip()
            if tag: attrs[tag]=val
        exp_accession=exp.attrib.get("accession","")
        run=runs[0].attrib.get("accession","")
        sample_alias=sample.attrib.get("alias","")
        libname=exp.findtext(".//LIBRARY_NAME") or ""
        exp_title=exp.findtext("TITLE") or ""
        # NCBI submitter alias is an explicit short form: NN-NN + DEX/ETH.
        alias_hits=re.findall(r"(?<![A-Za-z0-9])(\d{2}-\d{2})(DEX|ETH)(?![A-Za-z0-9])",sample_alias,re.I)
        lib_hits=re.findall(r"(?<![A-Za-z0-9])(\d{2}-\d{2})(DEX|ETH)(?![A-Za-z0-9])",libname,re.I)
        pairs={(x[0],x[1].upper()) for x in alias_hits+lib_hits}
        suffix,treatment=next(iter(pairs)) if len(pairs)==1 else ("","")
        attr_treat=attrs.get("treatment","").upper()
        if attr_treat in ("DEX","ETH") and treatment and attr_treat!=treatment: treatment=""
        elif attr_treat in ("DEX","ETH"): treatment=attr_treat
        isolate=attrs.get("isolate","")
        group="R" if isolate=="GC-Responder" or exp_title=="GC-Responder" else "NR" if isolate=="GC-nonResponder" or exp_title=="GC-nonResponder" else ""
        expected=S1B.get(suffix)
        external=sample.find("./IDENTIFIERS/EXTERNAL_ID[@namespace='BioSample']")
        biosample=external.text if external is not None else ""
        if expected:
            expected_code,expected_group=expected
            code_status="EXACT_S1B_SUFFIX_MATCH"
            group_status="PASS" if group==expected_group else "HOLD_GROUP_CONFLICT"
        else:
            expected_code="";expected_group=""
            code_status="NOT_LISTED_IN_S1B"
            group_status="NOT_COMPARABLE"
        if not suffix or not treatment or not group:
            status="HOLD_INCOMPLETE_SRA_METADATA"
        elif not expected:
            status="HOLD_S1A_S1B_SRA_CODE_CONFLICT"
        elif group!=expected_group:
            status="HOLD_GROUP_CONFLICT"
        else:
            status="PASS_EXPLICIT_CODE_GROUP_TREATMENT"
        rows.append({
            "run_accession":run,"experiment_accession":exp_accession,
            "sra_sample_accession":sample.attrib.get("accession",""),
            "biosample_accession":biosample,"sra_sample_alias":sample_alias,
            "library_name":libname,"donor_suffix_from_alias":suffix,
            "s1b_full_donor_code":expected_code,"sra_isolate_group":group,
            "s1b_group":expected_group,"group_status":group_status,
            "treatment":treatment,"code_status":code_status,"status":status
        })
    rows.sort(key=lambda x:x.get("run_accession",""))
    fields=list(rows[0].keys()) if rows else ["run_accession","status"]
    with (OUT/"donor_run_crosswalk.tsv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t",extrasaction="ignore");w.writeheader();w.writerows(rows)
    suffixes=sorted({x.get("donor_suffix_from_alias","") for x in rows if x.get("donor_suffix_from_alias")})
    per={}
    for suffix in suffixes:
        rr=[x for x in rows if x.get("donor_suffix_from_alias")==suffix]
        per[suffix]={"records":len(rr),"treatments":sorted(x.get("treatment","") for x in rr),
                     "group":rr[0].get("sra_isolate_group",""),
                     "s1b_code":rr[0].get("s1b_full_donor_code",""),
                     "s1b_code_status":rr[0].get("code_status",""),
                     "runs":[x.get("run_accession") for x in rr],
                     "biosamples":[x.get("biosample_accession") for x in rr]}
    matched=sorted({x.get("donor_suffix_from_alias") for x in rows if x.get("code_status")=="EXACT_S1B_SUFFIX_MATCH"})
    conflicts=sorted({x.get("donor_suffix_from_alias") for x in rows if x.get("code_status")=="NOT_LISTED_IN_S1B"})
    missing=sorted(set(S1B)-{x for x in suffixes})
    all_pairs=all(per[s]["records"]==2 and per[s]["treatments"]==["DEX","ETH"] for s in suffixes)
    r.update({"run_count":len({x.get("run_accession") for x in rows if x.get("run_accession")}),
              "biosample_count":len({x.get("biosample_accession") for x in rows if x.get("biosample_accession")}),
              "sra_donor_alias_count":len(suffixes),"explicit_s1b_code_match_count":len(matched),
              "unmatched_sra_donor_codes":conflicts,"s1b_donor_codes_absent_from_sra":missing,
              "sra_treatment_pairs_complete":all_pairs,"per_sra_donor_alias":per,
              "crosswalk_rows":rows})
    if len(rows)==16 and r["run_count"]==16 and r["biosample_count"]==16 and all_pairs and len(matched)==7 and conflicts==["18-49"] and missing==["18-29"]:
        r["technical_status"]="TECHNICAL_PASS_16_RUNS_7_OF_8_EXACT_S1B_DONOR_CODES"
        r["scientific_status"]="HOLD_ONE_DONOR_CODE_CONFLICT"
    else:
        r["technical_status"]="TECHNICAL_HOLD_INCOMPLETE_OR_CONFLICTING_CROSSWALK"
except Exception as e:
    r["error"]=type(e).__name__+": "+str(e)
    r["technical_status"]="HOLD_NCBI_EUTILS_METADATA"
(OUT/"result.json").write_text(json.dumps(r,indent=2)+"\n")
print(json.dumps({k:r.get(k) for k in ["technical_status","scientific_status","sra_uid_count","run_count","biosample_count","sra_donor_alias_count","explicit_s1b_code_match_count","unmatched_sra_donor_codes","s1b_donor_codes_absent_from_sra","sra_treatment_pairs_complete","error"]},indent=2))
