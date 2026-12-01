# 허혈성 뇌졸중 EAS/EUR 유전적 이질성 — 지도교수 검토용 의사결정 메모
2026-12-01 | 내부 검토용 초안 | Scientific HOLD | 외부 전달·투고 승인 없음

## 1. 연구 질문과 현재 결론
동아시아계(EAS)와 유럽계(EUR)의 허혈성 뇌졸중 subtype별 보고된 유전적 효과크기 차이가 실제 causal effect 차이를 의미하는지, 또는 LD, allele frequency, 정밀도, 연구 설계 차이로 설명 가능한지를 평가한다. 현재 공개 aggregate summary statistics만으로는 이 요인들의 인과적 기여도를 식별할 수 없다. 연구 성과는 새로운 causal locus 발견이 아니라, 기존 GWAS의 지역 수준 재분석에서 해석의 조건과 한계를 명시적으로 정량화한 것이다.

## 2. 교수님께 보여드릴 핵심 결과
| 구분 | 관찰 또는 검증 결과 | 허용되는 해석 |
|---|---|---|
| 고정 분석 집합 | 24 역사적 대표 SNP × 8 contrasts = 192; 158 evaluable, 34 HOLD | 전체 family를 유지한 조건부 비교 |
| rs2767060 T/C LAS | EAS beta .3582, SE .0680, P 1.38e-7, ALT AF .0596; EUR beta -.0090, SE .0297, P .7604, ALT AF .1603 | 보고 계수 차이 .3672; 최대분산 Bonferroni P .03282684, simultaneous interval [.010420,.723980] |
| 다른 3개 조건부 threshold 통과 | rs2129981 EUR/EAS SVS−CES 및 rs7203740 EAS SVS−CES | within-ancestry subtype 대비; 직접 case-case 효과가 아님 |
| 지역 정밀도 | 1099 SNP 중 962개 EAS SE가 큼; 695개 frequency-factor≤1 중 558개에서도 EAS SE가 큼 | 빈도 외 요인이 가능하나 N 또는 인과 기여도는 미식별 |
| 외부 LD | 1KG Phase3/30x와 HGDP 4 anchors에서 rs2767060 T AF 방향 일치, rs994544와 약한 dosage r; HGDP 비교 13/24 LD cells | reference sensitivity; cohort-matched LD나 독립 outcome replication 아님 |
| 분자근거 | coronary QTD000140 두 event, L1 CS 44/11, 공통 CS 36/44 및 9/11; restricted CCNY H4 max .03168/.13757 | 공식 LBF convention 근거 및 제한적 민감도; formal coloc/causal gene 미확정 |
| 코호트 | regression link unresolved EAS 1331/1735, EUR 1890/6399 LAS cases | log-OR/log-HR, phenotype, weights 및 variant inclusion 동등성 미확인 |

역사적 EAS LAS P=1.38e-7가 selection과 후속 결과에 재사용되었으며, EAS AIS P=.1193이다. 192개 Bonferroni adjustment는 사후 선택 편향을 보정하지 않는다. rs2767060의 hypothetical adverse shift .01042만으로 simultaneous interval이 0에 닿는다. rs994544는 post hoc이며 고정 family 밖이다. 따라서 발견이나 confirmatory ancestry interaction으로 발표하지 않는다.

## 3. 교수님께 요청할 결정 (우선순위 순)
| 결정 | 권고 | 필요한 승인 또는 근거 |
|---|---|---|
| D1 논문의 목표 | Track B 탐색적 secondary analysis를 내부 검토하되 Track A 확증 연구는 별도로 유지 | 연구 범위와 논문화 가치에 대한 지도교수 판단 |
| D2 가장 먼저 확보할 데이터 | 기존 GIGASTROKE LAS source별 aggregate beta/SE 및 cohort model/phenotype linkage | 합법적 공개 자료 또는 승인된 협업; 사례 수를 meta-analysis weight로 대체 금지 |
| D3 독립 validation | 우선 EAS rs2767060 association; 이후 EAS/EUR contrast | independent cases AND controls, 동일 phenotype/allele/effect scale, 승인된 prospective protocol #950 |
| D4 분자기전 | 별도 충분한 signal LBF/LD/coverage가 확보될 때 재개 | QTL L1 convention은 확보; GWAS-side signal, reciprocal coverage, QTL portability 미충족 |
| D5 연구윤리·자료 공개 | 연구책임자 판단 후 진행 | ethics determination, 이용약관, 저자·기여·COI·funding·공개 범위 확정; 현재 승인 없음 |

## 4. 데이터 확보에 따른 연구 분기
A. 기존 LAS source-level 자료가 확보되면 동일 phenotype 및 model/scale subset의 effect contrast를 우선 평가한다. 가능한 경우 실제 inverse-variance weight와 variant contribution을 사용하고 불가능하면 HOLD를 유지한다. Hypothetical subgroup 구성은 실제 bias 추정으로 해석하지 않는다.
B. 독립 EAS 자료가 확보되면 #950의 순차 endpoint A(방향성 EAS association)를 승인 후 고정하고, 별도 eligible EUR 자료가 있는 경우에만 endpoint B(ancestry contrast)를 평가한다. 표적 allele, build, beta/log-OR 또는 명시된 다른 scale, SE/P/EAF, per-variant case/control N 및 QC, recruitment, subtype criteria, model/covariates, discovery overlap이 필요하다. 자료 접근이나 외부 요청은 아직 시행하지 않는다.
C. #972의 720개 가상 power 시나리오에서 EAS effect retention 50%, EUR beta=0, EAS/EUR SE=.08/.04, rho=0 가정 시 A power .609795, known covariance joint .481450, conservative joint .263586. 이는 설계 비교이며 실제 표본 수, 달성 가능한 N 또는 bias 추정값이 아니다. 실제 모집/유전형 자료가 없으므로 예산·N을 제안하지 않는다.
D. 적격 자료가 없으면 동일한 공개 검색/재다운로드/시뮬레이션 튜닝을 중단한다. #997의 5개 추가 후보는 0/5 immediate replication eligible; 전 세계 부재의 증명은 아니다. #999의 QTL-only coverage 기본 수치 통과는 양방향 signal coverage 또는 PP.H4가 아니다. Track B의 제한된 결과를 교수 검토 후 판단하며 Track A HOLD를 유지한다.

## 5. 현재 교수 검토 자료
- Brief Report: https://github.com/kimtk94/IS_Analysis_V3/pull/1001 — 1870 whitespace words, 2 tables + 1 original figure, run 46661392840 / artifact 15495070457, 12/12 manifest checks documented. Private Drive package https://drive.google.com/file/d/1iRNEKYUGHyLHqQ194OB7fV4zKVBEbRyR/view
- Full v10: https://github.com/kimtk94/IS_Analysis_V3/pull/994 — run 46656993565 / artifact 15491384270.
- Reviewer and reporting crosswalk: #1000, 18 questions (6 bounded ANSWER, 5 PARTIAL, 7 HOLD), no actual peer review.
- Source gates: #997 (independent LAS), #999 (QTL source convention), #950 (unapproved replication protocol), #972 (hypothetical power).
- Existing GIGASTROKE/GBMI, SuSiEx/SuShiE and other methods already cover broad heterogeneity/ancestry-aware inference. Incremental local interpretation is the provisional novelty; no first-ever or priority claim.

## 6. 회의 종료 시 필요한 합의
Track A/B 범위, 데이터 접근 검토 가능 여부와 책임자, 실제 비교 가능한 cohort/estimand의 조건, 연구윤리 및 재현성·논문 제출 기준을 결정한다. 학술지 후보는 현재 범위상 조건부 검토이며 게재 보장 없음. 아직 교수님의 판단이나 승인을 받은 것으로 표시하지 않는다. 다음 실질적 연구는 승인된 source 또는 새로운 적격 자료에 따라 달라진다. DOI 6개는 식별자 수준이며 최종 서지 검증은 내부 원고의 별도 미완료 항목이다.

No new association, formal colocalization, independent replication, external inquiry, submission, main merge, schedule change or other-worker edit. Technical decision memo only; Scientific HOLD.
