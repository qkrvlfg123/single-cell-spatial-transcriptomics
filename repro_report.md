# 재실행 일치 확인 결과

확인 날짜 2026-12-06. 생성 도구 `repro_check.py`.

같은 입력으로 두 번 실행해 결과 CSV 를 바이트 단위로 비교한 기록. 두 번째 실행은 조건을 하나 바꿈 - `PYTHONHASHSEED` 를 다른 값으로 두고, 코드와 데이터를 복사한 임시 폴더 경로도 다르게 둠. 스레드 수는 1 로 고정(병렬 축약 순서가 바뀌면 부동소수점 합이 달라질 수 있음).

## 환경

| 항목 | 값 |
| --- | --- |
| python | 3.12.13 |
| scanpy | 1.12.6 |
| squidpy | 1.8.4 |
| anndata | 0.13.4 |
| numpy | 2.5.5 |
| pandas | 3.1.1 |
| scikit-learn | 1.9.1 |

## 비교 결과

- check_numbers.py 를 두 조건(PYTHONHASHSEED 0/12345, 서로 다른 작업 폴더)으로 돌려 종료 코드 0 와 출력 일치
- 분석 7단계 2회 실행 - 결과 CSV 12개가 바이트 단위로 일치
- 커밋된 결과 CSV 12개와 바이트 단위로 일치
- 커밋본에만 있는 CSV 5개는 비교 범위 밖(Enrichr 호출 단계): ['01_scrna_pbmc3k/de_fcgr3a_vs_cd14_mono.csv', '01_scrna_pbmc3k/de_mono_naive_depth_biased.csv', '01_scrna_pbmc3k/enrich_GO_BP_up_CD14.csv', '01_scrna_pbmc3k/enrich_GO_BP_up_FCGR3A.csv', '01_scrna_pbmc3k/gsea_hallmark.csv']

## 덮지 못한 범위

- 작업 1 의 `step4_de_pathway.py` 는 gseapy 가 Enrichr 서버를 호출함. 서버의 유전자 집합 버전이 바뀌면 결과가 달라지므로 재실행 비교에 넣지 않음. 커밋된 enrich/gsea CSV 와 문서 수치의 대조는 `check_numbers.py` 가 담당.
- 원본 데이터 다운로드(scanpy·squidpy 내장 로더)는 외부에서 받는 단계라 비교 대상이 아님.
- 그림(PNG)은 생성 시각이 바이트에 섞여 재실행마다 달라지므로 비교하지 않음.
- h5ad 중간 파일은 압축 메타데이터가 실행마다 달라질 수 있어 비교하지 않음. 문서가 인용하는 결과 CSV 를 비교 대상으로 둠.
