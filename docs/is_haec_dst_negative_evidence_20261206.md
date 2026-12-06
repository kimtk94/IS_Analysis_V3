# IS-04 | HAEC differential splicing evidence, 2026-12-06

Status: supplemental treatment-response evidence complete; regional genetic QTL and scientific validation HOLD. Fixed192/158/34 unchanged.

## Source and actual execution
Golebiewski et al., AJHG, DOI 10.1016/j.ajhg.2026.01.010. 53 HAEC lines, IL-1β versus untreated. Public Data S1 workbook: https://ars.els-cdn.com/content/image/1-s2.0-S0002929726000327-mmc2.xlsx
Downloaded HTTP 200, 5,079,437 bytes, SHA256 0dacc5a01c4aa8b9cb7f10ff31f4c1b8d6d02882dfebc6747a37b2586568ada0. Parsed nine sheets, including contents and S1–S8, using Python/openpyxl read-only. No complete HAEC nominal cis-sQTL association table in this workbook; S7 concerns GTEx PROCR and DMAC2. S4 contains 39,909 nonempty gene-label rows after four header rows. Exact uppercase gene label screening: CCNY 5, CCNY-AS1 0, FZD8 0.

## Fixed candidate negative finding
All five CCNY rows fail the published joint differential-splicing gate (absolute delta PSI >=0.05 and adjusted p <0.05). Two distinct intron clusters; rows are not independent. Maximum absolute delta PSI 0.027342464; minimum nominal p 0.024593756; minimum adjusted p 0.142977272. Source delta PSI sign convention preserved (NT minus IL1B in the five rows). No recalculated FDR or changed thresholds. No exact gene-label match does not establish absence of a transcript or biological response.

TH local readback equality verified: haec_cascade_public_source.json SHA256 15da14747f038d12ff2a621ae8fcc62f7c363bd2671bbc1d068f61532bc7db62; haec_ccny_dst.json SHA256 d45cd91086adc134492d671f4594579df9efcea51b9c3e448d6d44d76a083542. Raw workbook not uploaded.

## Reproduce fixed-label summary
```python
import hashlib, io, urllib.request, openpyxl
url = "https://ars.els-cdn.com/content/image/1-s2.0-S0002929726000327-mmc2.xlsx"
with urllib.request.urlopen(url, timeout=30) as response:
    payload = response.read(6_000_001)
assert hashlib.sha256(payload).hexdigest() == "0dacc5a01c4aa8b9cb7f10ff31f4c1b8d6d02882dfebc6747a37b2586568ada0"
book = openpyxl.load_workbook(io.BytesIO(payload), read_only=True, data_only=True)
rows = iter(book["Table S4"].values)
for _ in range(3):
    next(rows)
header = next(rows)
counts = dict.fromkeys(("CCNY", "CCNY-AS1", "FZD8"), 0)
matched = []
n = 0
for row in rows:
    if not row[0]:
        continue
    n += 1
    gene = str(row[0]).strip().upper()
    if gene in counts:
        counts[gene] += 1
        matched.append(dict(zip(header, row)))
assert n == 39909 and counts == {"CCNY": 5, "CCNY-AS1": 0, "FZD8": 0}
passed = [r for r in matched if abs(float(r["deltapsi"])) >= .05 and float(r["p.adjust"]) < .05]
assert len(passed) == 0
print(counts, len(passed), max(abs(float(r["deltapsi"])) for r in matched), min(float(r["p.adjust"]) for r in matched))
```

## Alternative source
FinnGen PBMC multiome DOI 10.1038/s41586-026-11078-2 (1,108 Finnish donors). Official data page and public browser returned HTTP 200. No summary-statistics file or verified regional association obtained. Use the documented access process; no registration or external request submitted. Europe PMC full-text probes returned 404 and timeout; no automatic retry.

## Scientific boundary
This is a condition-level splicing contrast, not a genotype effect, an independent LAS association, or formal colocalization. It does not support a positive CCNY splicing mechanism under the specified condition and threshold, nor exclude other conditions or a genetic mechanism. Do not treat the two intron clusters as five independent experiments. No MR, fine-mapping, formal coloc, or new significance tests. Keep Scientific HOLD until qualified regional QTL and independent LAS data are available. Drive readback pending.
