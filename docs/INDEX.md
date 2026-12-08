# Master_Degree 연구 목차

이 저장소의 연구 문서를 주제별로 찾아가기 위한 목차입니다. 각 연구의 **현재 상태는 해당 마스터 문서가 기준**이며, 이 파일은 링크와 위치만 정리합니다. 과학적 판단(PASS/HOLD)은 여기서 새로 내리지 않습니다.

## 연구 프로그램

| 연구 | 우선순위 | 마스터 문서 | 한 줄 요약 |
|---|---|---|---|
| **IS** (허혈성 뇌졸중) | 학위 메인 | [IS_MASTER.md](IS_MASTER.md) | BBJ 동아시아 뇌졸중 GWAS → 분자 수렴 → 세포 유형 기능 검증 |
| **CKD** (만성 콩팥병) | 학위 연구 | [ckd_data_acquisition_status.md](ckd_data_acquisition_status.md) | UKB-PPP cis-pQTL 기반 단백체 MR 스크리닝 (EUR 발견, EAS 재현) |
| **MUSCLE** (저항운동 반응) | 비-IS | [MUSCLE_MASTER.md](MUSCLE_MASTER.md) | 저항운동 trainability 유전자좌의 골격근 멀티오믹스 수렴 |
| **Ocular** (안과) | 비-IS | [ocular/](ocular/) | GEO 단일세포 데이터 기반 Gate 감사 |
| **CKM→IS** (교수 제안서 P0–P6) | 제안서 | 마스터 문서 없음 | CKM 위험요인 → 뇌졸중 GWAS 근거 게이트. 상태는 [is/IS_SCIENTIFIC_GATE_AUDIT_20261122.md](is/IS_SCIENTIFIC_GATE_AUDIT_20261122.md) 참고 |
| **Glaucoma** (녹내장) | 비-IS | 마스터 문서 없음 | 공개 SRA 전사체 정량화와 GC responder 소스 검증, 결과는 열린 PR에만 있음 |
| **Skin**, **Metabolic Resilience** | 보류 | 마스터 문서 없음 | Skin은 짧은 부속 논문 후보, Metabolic Resilience는 CKD·CKM 장에 흡수. [포트폴리오 결정](research/topic_portfolio_decision_20261209.md) |
| **Oral, HCC, Radiomics** | 중단 (2026-12-09) | 마스터 문서 없음 | 신규성·실현 가능성 부족으로 중단. 브랜치는 보존. [포트폴리오 결정](research/topic_portfolio_decision_20261209.md) |

주제별 계속·보류·중단 결정과 외부 후보 주제 파일럿은 [research/topic_portfolio_decision_20261209.md](research/topic_portfolio_decision_20261209.md)에 있습니다. 연구 방향과 기준은 [RESEARCH_DIRECTION_WON_HIGH_IMPACT_20261015.md](RESEARCH_DIRECTION_WON_HIGH_IMPACT_20261015.md)와 [HIGH_IMPACT_WORKFLOW_BASELINE_20261015.md](HIGH_IMPACT_WORKFLOW_BASELINE_20261015.md), 범위 점검은 [RESEARCH_SCOPE_COVERAGE_AUDIT_20261015.md](RESEARCH_SCOPE_COVERAGE_AUDIT_20261015.md)를 보세요.

## IS 문서

- 4개 핵심 locus(FGF5, ALDH2, SH3PXD2A, COL4A2)의 근거 감사: [is/IS_FOUR_LOCUS_EVIDENCE_AUDIT_20261122.md](is/IS_FOUR_LOCUS_EVIDENCE_AUDIT_20261122.md)
- 고정 24개 후보 근거 행렬: [research/is_fixed24_evidence_matrix_20261202.md](research/is_fixed24_evidence_matrix_20261202.md)
- 과학적 게이트 감사: [is/IS_SCIENTIFIC_GATE_AUDIT_20261122.md](is/IS_SCIENTIFIC_GATE_AUDIT_20261122.md), [is/IS_P3_ABF_VS_SUSIE_GATES_20261017.md](is/IS_P3_ABF_VS_SUSIE_GATES_20261017.md)
- 후보 전반 coloc 전략: [is/IS_CANDIDATE_WIDE_COLOC_STRATEGY_20261122.md](is/IS_CANDIDATE_WIDE_COLOC_STRATEGY_20261122.md)
- 독립 재현 데이터셋 결정: [is/IS_P15_INDEPENDENT_REPLICATION_DATASET_DECISION_20261018.md](is/IS_P15_INDEPENDENT_REPLICATION_DATASET_DECISION_20261018.md)
- P3A 세부 기록(약 31건, GTEx / ROSMAP / GIGASTROKE 원본 검증 등): [is/](is/) 폴더에서 `IS_P3A_*` 파일
- 증거 원본(JSON/TSV): [is/evidence/](is/evidence/)

## CKD 문서 (단계 순서)

1. 데이터 확보: [ckd_data_acquisition.md](ckd_data_acquisition.md), 상태 [ckd_data_acquisition_status.md](ckd_data_acquisition_status.md)
2. Stage 1 MR: [ckd_stage1_mr.md](ckd_stage1_mr.md)
3. Stage 2 후보: [ckd_stage2.md](ckd_stage2.md) → coloc [ckd_stage2b_coloc.md](ckd_stage2b_coloc.md) → SuSiE [ckd_stage2c_susie.md](ckd_stage2c_susie.md)
4. Stage 3A 신장 근거: [ckd_stage3a_kidney.md](ckd_stage3a_kidney.md)
5. 서버와 Drive 설정: [ckd_server_drive_setup.md](ckd_server_drive_setup.md)

## MUSCLE 문서

- [MUSCLE_MASTER.md](MUSCLE_MASTER.md) (단계 계획), [MUSCLE_STAGE2A.md](MUSCLE_STAGE2A.md) (GTEx 골격근 변이-유전자 매핑)
- Colab 노트북: [../notebooks/MUSCLE_STAGE1_COLAB.ipynb](../notebooks/MUSCLE_STAGE1_COLAB.ipynb)

## 논문, 그림, 감사

- 논문 그림 파이프라인: [PUBLICATION_FIGURES.md](PUBLICATION_FIGURES.md)
- 논문 추론 감사: [PUBLICATION_INFERENCE_AUDIT_20261128.md](PUBLICATION_INFERENCE_AUDIT_20261128.md)

## 실행 환경과 운영

- 처음 시작하기(Colab, `CODE_ROOT`/`WORK_ROOT`): 저장소 [README.md](../README.md), [v3_migration_guide.md](v3_migration_guide.md)
- 서버 배포: [server_deployment.md](server_deployment.md)
- 자동 다음 단계 실행: [is_auto_next.md](is_auto_next.md), [타이머](is_auto_next_timer.md), [서버 롤아웃](is_auto_next_server_rollout.md)
- 저장소 정리 기록: [repository_cleanup_20261124.md](repository_cleanup_20261124.md)

## 저장소와 데이터 위치

| 대상 | 위치 |
|---|---|
| 코드와 문서 | GitHub `kimtk94/Master_Degree` (이 저장소) |
| 영구 데이터, 결과 | Google Drive `MyDrive/Master_Degree` (`WORK_ROOT`) |
| 구버전 | `kimtk94/IS_Analysis` (legacy, 중복 분석 금지) |
| 연구 도구 | `kimtk94/Paper_AI_Assistant` (논문 검색, SKKU PubMed 계보) |

원자료와 큰 결과물은 Git에 올리지 않고 Drive에 둡니다.
