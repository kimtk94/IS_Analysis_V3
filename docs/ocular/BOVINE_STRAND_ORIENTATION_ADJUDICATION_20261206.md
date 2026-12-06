# PRJNA315985 strand-orientation and fixed-12 QL evidence adjudication — 2026-12-06

## Decision
- Keep the archived **uniform unstranded fixed-12 QL analysis** as an exploratory sensitivity result only.
- Do not treat the later **FR-stranded 4/12 quantification** as a complete or protocol-concordant matrix.
- Do not run the RF remaining-11 workflow: its current pilot gate uses SRR5126229, which is empirically FR-dominant and therefore cannot pass an RF gate.
- Keep biological inference, responder-specific interaction, and independent cross-species validation at **HOLD**.

## 1. Published protocol and software semantics
The 2017 PRJNA315985 paper states that libraries were prepared with the **Illumina TruSeq Stranded mRNA** kit (Cat. RS-122-2101), paired-end 2×100 bp. Its methods do not document a sample-specific orientation change. Source: https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0169671

Illumina's protocol guidance states that TruSeq Stranded mRNA Read 1 maps to the antisense strand and Read 2 to the sense strand: https://knowledge.illumina.com/library-preparation/rna-library-prep/library-preparation-rna-library-prep-faq-list/000001233

Kallisto defines `--rf-stranded` as first read reverse and `--fr-stranded` as first read forward: https://pachterlab.github.io/kallisto/manual

Therefore, **RF is the kit-consistent expectation**. The empirical read-orientation distribution below conflicts with a single uniform expectation; it must not be resolved by forcing FR or RF.

## 2. Empirical 100,000-pair orientation diagnostics
The 12-run workflow sampled 100,000 pairs per run and quantified unstranded, RF, and FR pseudoalignment counts. Classification here is descriptive:
- FR-dominant: FR/(FR+RF) ≥ 0.90
- RF-dominant: RF/(FR+RF) ≥ 0.90
- mixed: neither orientation reaches 0.90

| Run | Strain | Group | Treatment | Unstranded | RF | FR | Class |
|---|---|---|---|---:|---:|---:|---|
| SRR5126228 | BTM56 | R | EtOH | 82,454 | 42,543 | 41,231 | mixed |
| SRR5126229 | BTM80 | N | DEX | 81,958 | 2,510 | 81,070 | FR |
| SRR5126230 | BTM64 | R | DEX | 84,306 | 83,448 | 2,401 | RF |
| SRR5126231 | BTM73 | N | DEX | 81,875 | 2,251 | 80,966 | FR |
| SRR5126232 | BTM81 | N | DEX | 83,242 | 43,053 | 41,632 | mixed |
| SRR5126233 | BTM81 | N | EtOH | 83,750 | 43,224 | 42,001 | mixed |
| SRR5126234 | BTM64 | R | EtOH | 83,959 | 2,221 | 83,179 | FR |
| SRR5126235 | BTM73 | N | EtOH | 82,492 | 81,560 | 2,210 | RF |
| SRR5126236 | BTM80 | N | EtOH | 83,587 | 2,201 | 82,757 | FR |
| SRR5126237 | BTM61 | R | EtOH | 82,510 | 81,629 | 2,408 | RF |
| SRR5126238 | BTM56 | R | DEX | 83,086 | 41,663 | 43,155 | mixed |
| SRR5126239 | BTM61 | R | DEX | 83,545 | 43,162 | 41,980 | mixed |

Totals: **4 FR-dominant, 3 RF-dominant, 5 mixed**. The six DEX/EtOH strain pairs have matching orientation class in only **3/6** strains (BTM56, BTM80, BTM81). No strain has both arms RF-dominant. The only fully matched FR pair is BTM80; BTM56 and BTM81 are both mixed. This is not sufficient to construct a protocol-concordant stranded differential-expression matrix.

## 3. Uniform unstranded fixed-12 QL archive — provenance verified
Archive: `glau-bovine-unstranded-fixed12-ql-15907362901.zip`
- Size: 6,085,520 bytes
- SHA256: `5f579b37b7c81f86a7e58ffca7b48c3d221c74c4bd28ba73913357e1fbe2f720`
- ZIP CRC: PASS
- All 12 source quantification artifacts were downloaded and checked against `sources.json`: **12/12 byte-size, SHA256, and ZIP CRC PASS**.
- Every source artifact reports 60,362 transcript targets and uses Kallisto with **no strand flag**.
- The archive scope is explicitly “Uniform unstranded sensitivity only”; it is not a stranded primary analysis.

Archived edgeR QL summary:

| Model | Contrast | Rank | Residual df | Tested genes | FDR < 0.05 | Fixed40 FDR < 0.05 |
|---|---|---:|---:|---:|---:|---:|
| base | average DEX | 8 | 4 | 15,201 | 4,553 | 36/40 |
| base | NR DEX | 8 | 4 | 15,201 | 654 | 12/40 |
| base | interaction | 8 | 4 | 15,201 | 0 | 0/40 |
| adjusted | average DEX | 10 | 2 | 15,201 | 2,465 | 31/40 |
| adjusted | NR DEX | 10 | 2 | 15,201 | 120 | 8/40 |
| adjusted | interaction | 10 | 2 | 15,201 | 0 | 0/40 |

The adjusted model's exact formula must remain linked to its original analysis code before describing its covariates in a manuscript. The rank/df alone do not establish that formula.

## 4. Strict numerical replay adjudication
Replay archive: `GLAU_BTM81_QL_discrepancy_15952916514.zip`
- Size: 2,769 bytes
- SHA256: `5a31006152df4e8230ca6b0741a3a527ba84e37c6f93bda3b0bcc197cc90dc4f`
- ZIP CRC: PASS
- The strict script exits nonzero because it asserts zero direction mismatches.
- All six contrasts have **zero FDR-membership mismatches**.
- Maximum absolute logFC difference is 2.84×10⁻¹⁰.
- Three direction flips occur only in the base NR contrast; original and replayed logFC values are approximately 10⁻¹⁵ and FDR=1.
- Direct readback of `lengthscaled_counts.tsv.gz` confirms all three affected genes have zero estimated counts in all six NR libraries (**18/18 values = 0**).
- Across the six archived QL result tables, 17 negative F-statistics were found; all 17 have P=1 and FDR=1, with minimum F approximately −7.97×10⁻⁹.

Interpretation: the strict replay **remains technically HOLD** because the exact sign assertion fails. The observed differences are consistent with floating-point sign noise at zero support and do not alter any FDR membership. Do not rewrite the historical strict-replay status as PASS.

## 5. Later FR/RF quantification workflows are separate
- FR workflow run 47368740671: 4/12 jobs quantified with `--fr-stranded`; 8/12 stopped at the FR orientation gate. The four FR outputs are technical results under that flag, not proof that FR matches the reported kit.
- RF pilot run 47366731816: SRR5126229 failed the RF gate because its sample is FR-dominant (RF 2,510 vs FR 81,070 in the 100k sample). This does not test or disprove RF quantification on the three RF-dominant runs.
- The FR and RF workflows must not be conflated with the earlier uniform unstranded fixed-12 QL archive.

## 6. Next admissible work
1. Compare original ENA FASTQ orientation with the SRA/fasterq-dump-derived reads for representative FR, RF, and mixed runs (e.g., SRR5126229, SRR5126230, SRR5126232), using bounded read samples and source checksums.
2. Retrieve per-run library construction metadata or obtain authoritative clarification of whether orientation was transformed between source archives.
3. Until resolved, retain the uniform unstranded QL analysis as a sensitivity only; do not mix per-sample FR/RF/unstranded counts into one primary model.
4. Do not fit or claim a new Bovine differential-expression result from the four FR-only quantifications.
5. Preserve the fixed50/40 orthology mapping and all negative/discordant results; do not change thresholds or panel membership.

## Evidence IDs
- Design artifact 15859108727 (SHA256 `52d426864e531f2eb3b82adfadf057f04226b9b78e0022aae8e553d0a39a645e`)
- Uniform unstranded fixed-12 QL archive 15907362901
- Strict replay discrepancy archive 15952916514
- FR quantification run 47368740671
- RF pilot run 47366731816
