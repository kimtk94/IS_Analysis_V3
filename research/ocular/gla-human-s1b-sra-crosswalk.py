#!/usr/bin/env python3
"""Map PRJNA729873 public SRA records to the eight RNA-seq cell strains explicitly named in PMC9140469 Supplementary Table S1b.

No pairing by accession order or numeric suffix. Only literal donor-code and treatment metadata matches are accepted.
"""
import concurrent.futures
import csv
import hashlib
import io
import json
import pathlib
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

OUT = pathlib.Path("evidence")
OUT.mkdir(parents=True, exist_ok=True)
CODES = {
    "OCHD18-39": "R",
    "OCHD18-53": "R",
    "OCHD19-03": "R",
    "OCHD19-04": "R",
    "OCHD18-29": "NR",
    "OCHD18-52": "NR",
    "OCHD18-56": "NR",
    "OCHD19-02": "NR",
}
FIELDS = [
    "run_accession", "experiment_accession", "sample_accession",
    "sample_title", "sample_alias", "library_name", "library_layout",
    "library_strategy", "library_source", "library_selection",
    "instrument_platform", "instrument_model"
]

def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()

def fetch(url: str, cap: int = 500_000) -> bytes:
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "MASTER-DEGREE-public-source-audit/1.0",
                 "Accept-Encoding": "identity"}
    )
    with urllib.request.urlopen(req, timeout=45) as response:
        data = response.read(cap + 1)
    if not data or len(data) > cap:
        raise ValueError(f"empty or over-cap response: {url}")
    return data

params = {
    "accession": "PRJNA729873",
    "result": "read_run",
    "fields": ",".join(FIELDS),
    "format": "tsv",
    "limit": "0",
}
url = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + urllib.parse.urlencode(params)
report = {
    "bioproject": "PRJNA729873",
    "paper_doi": "10.3390/genes13050882",
    "supplement_table": "S1b",
    "explicit_donor_groups": CODES,
    "scientific_status": "HOLD",
    "technical_status": "HOLD",
    "limits": [
        "No donor pairing by run order or numeric suffix",
        "Only literal donor-code and explicit treatment metadata matches are accepted",
        "Supplement Table S1b classifies cell strains; SRA-to-strain linkage must be explicit in public accession metadata",
        "This metadata audit does not replace FASTQ provenance, count QC, or model validation"
    ]
}
try:
    raw = fetch(url, 2_000_000)
    (OUT / "prjna729873_read_run.tsv").write_bytes(raw)
    report["ena_report_sha256"] = sha(raw)
    rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8")), delimiter="\t"))
    report["run_count"] = len(rows)
    report["unique_run_count"] = len({r.get("run_accession") for r in rows})
    report["unique_sample_count"] = len({r.get("sample_accession") for r in rows if r.get("sample_accession")})
    report["expected_bioproject_run_count"] = 16
    report["run_inventory_pass"] = len(rows) == 16 and report["unique_run_count"] == 16
    if not report["run_inventory_pass"]:
        raise ValueError("Expected exactly 16 unique run records")
except Exception as exc:
    report["technical_status"] = "HOLD_RUN_INVENTORY"
    report["error"] = type(exc).__name__ + ": " + str(exc)
    (OUT / "result.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    raise SystemExit(0)

def inspect_sample(row):
    run = row.get("run_accession", "")
    sample = row.get("sample_accession", "")
    rec = {
        "run_accession": run,
        "experiment_accession": row.get("experiment_accession", ""),
        "sample_accession": sample,
        "sample_title_from_run_report": row.get("sample_title", ""),
        "sample_alias_from_run_report": row.get("sample_alias", ""),
        "library_name_from_run_report": row.get("library_name", ""),
        "status": "HOLD",
    }
    if not sample:
        rec["error"] = "missing sample_accession"
        return rec
    try:
        data = fetch("https://www.ebi.ac.uk/ena/browser/api/xml/" + urllib.parse.quote(sample), 300_000)
        root = ET.fromstring(data)
        rec["biosample_xml_sha256"] = sha(data)
        rec["biosample_alias"] = root.attrib.get("alias", "")
        title = root.findtext(".//TITLE") or ""
        rec["biosample_title"] = title
        attrs = {}
        for node in root.findall(".//SAMPLE_ATTRIBUTE"):
            tag = (node.findtext("TAG") or "").strip()
            value = (node.findtext("VALUE") or "").strip()
            if tag:
                attrs[tag] = value
        rec["attributes"] = attrs
        texts = [
            rec["sample_title_from_run_report"], rec["sample_alias_from_run_report"],
            rec["library_name_from_run_report"], rec["biosample_alias"],
            rec["biosample_title"], *attrs.keys(), *attrs.values()
        ]
        joined = " | ".join(x for x in texts if x)
        donor_hits = sorted(code for code in CODES if code in joined)
        rec["explicit_donor_codes"] = donor_hits
        rec["responder_group"] = CODES[donor_hits[0]] if len(donor_hits) == 1 else ""
        if len(donor_hits) != 1:
            rec["treatment"] = ""
            rec["status"] = "HOLD_DONOR_CODE_NOT_UNIQUE"
            return rec
        # Treatment must be explicit in one of the sample/library fields; do not infer from run order.
        treat_text = " | ".join(x for x in [
            rec["sample_title_from_run_report"], rec["sample_alias_from_run_report"],
            rec["library_name_from_run_report"], rec["biosample_alias"],
            rec["biosample_title"], *attrs.keys(), *attrs.values()
        ] if x)
        has_dex = bool(re.search(r"\bDEX\b|dexamethasone", treat_text, re.I))
        has_eth = bool(re.search(r"\bETH\b|ethanol|vehicle", treat_text, re.I))
        if has_dex ^ has_eth:
            rec["treatment"] = "DEX" if has_dex else "ETH"
            rec["status"] = "PASS_EXPLICIT_DONOR_AND_TREATMENT"
        else:
            rec["treatment"] = ""
            rec["status"] = "HOLD_TREATMENT_NOT_UNIQUE"
        return rec
    except Exception as exc:
        rec["error"] = type(exc).__name__ + ": " + str(exc)
        return rec

with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
    audited = list(pool.map(inspect_sample, rows))
audited.sort(key=lambda x: x["run_accession"])
# Keep only safe, relevant public fields in the tabular crosswalk.
columns = [
    "run_accession", "experiment_accession", "sample_accession",
    "sample_title_from_run_report", "sample_alias_from_run_report",
    "library_name_from_run_report", "biosample_alias", "biosample_title",
    "explicit_donor_codes", "responder_group", "treatment", "status",
    "biosample_xml_sha256", "error"
]
with (OUT / "donor_run_crosswalk.tsv").open("w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", extrasaction="ignore")
    writer.writeheader()
    for rec in audited:
        safe = dict(rec)
        safe["explicit_donor_codes"] = ";".join(rec.get("explicit_donor_codes", []))
        writer.writerow(safe)
# Keep full public attribute payload in a separate restricted-scope audit file; omit demographic attributes.
for rec in audited:
    rec.pop("attributes", None)
report["sample_audit"] = audited
report["biosample_xml_read_count"] = sum(bool(x.get("biosample_xml_sha256")) for x in audited)
report["explicit_donor_code_count"] = sum(len(x.get("explicit_donor_codes", [])) == 1 for x in audited)
report["explicit_donor_and_treatment_count"] = sum(x.get("status") == "PASS_EXPLICIT_DONOR_AND_TREATMENT" for x in audited)
counts = {}
for code in CODES:
    subset = [x for x in audited if code in x.get("explicit_donor_codes", [])]
    counts[code] = {
        "group": CODES[code],
        "records": len(subset),
        "treatments": sorted(x.get("treatment") for x in subset if x.get("treatment"))
    }
report["per_strain_crosswalk"] = counts
complete = (
    len(rows) == 16
    and all(counts[c]["records"] == 2 and counts[c]["treatments"] == ["DEX", "ETH"] for c in CODES)
    and report["explicit_donor_and_treatment_count"] == 16
)
report["technical_status"] = "TECHNICAL_PASS_COMPLETE_EXPLICIT_S1B_CROSSWALK" if complete else "TECHNICAL_HOLD_INCOMPLETE_EXPLICIT_S1B_CROSSWALK"
report["scientific_status"] = "HOLD"
(OUT / "result.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps({
    "technical_status": report["technical_status"],
    "scientific_status": report["scientific_status"],
    "run_count": report["run_count"],
    "biosample_xml_read_count": report["biosample_xml_read_count"],
    "explicit_donor_code_count": report["explicit_donor_code_count"],
    "explicit_donor_and_treatment_count": report["explicit_donor_and_treatment_count"],
    "per_strain_crosswalk": counts,
}, indent=2))
