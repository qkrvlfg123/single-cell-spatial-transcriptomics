# 단일세포 · 공간전사체 분석

공개 데이터로 scRNA-seq와 공간전사체(Visium)를 직접 분석하고 생물학적으로 해석한 프로젝트.
각 단계의 스크립트에는 수행 내용, 이유, 생물학적 의미를 한국어 주석으로 남겼고, 해석과 한계는 폴더별 README에 정리했다.

**핵심 결과: QC 후 PBMC3k 2,638세포를 9개 세포타입으로 annotation · Visium 마우스 뇌 2,683 spot을 좌표 없이 19개 공간 도메인으로 식별(인접 spot이 같은 클러스터일 비율 0.724, 라벨 무작위 0.064)**

단핵구 아형 차등발현에서 시퀀싱 깊이 차이로 인한 편향을 발견해 downsampling 으로 보정(DE 유전자 277개 → 50개).

| 작업 | 데이터 | 내용 | 문서 |
|---|---|---|---|
| 1. scRNA-seq | 10x PBMC3k (2,700 cells) | QC → 정규화 → 클러스터링 → 세포타입 annotation → 차등발현·경로분석 | [01_scrna_pbmc3k/README.md](01_scrna_pbmc3k/README.md) |
| 2. 공간전사체 | 10x Visium 성체 마우스 뇌 (2,702 spots) | QC → 공간 도메인 → 공간 변이 유전자 → deconvolution | [02_spatial_visium/README.md](02_spatial_visium/README.md) |

**그림 38장이 각각 무엇을 보이고 왜 그 형태인지는 [`docs/시각화보고서.md`](docs/시각화보고서.md) ([PDF](docs/시각화보고서.pdf), 28쪽)에 정리.** 그림마다 보이는 것·형태를 고른 이유·읽는 법·그 그림이 가른 판단을 적었고, 38장 전체에 적용한 설계 원칙 여덟 가지를 앞에 둠. 이 문서의 수치가 결과 CSV·다른 README 와 어긋나지 않는지는 `check_numbers.py` 가 대조하고, 그 대조가 실제로 잡는지는 `numbers_selftest.py` 의 사례 S21~S24 로 확인.

진행 상황은 [PROGRESS.txt](PROGRESS.txt) 참고.

처음 읽는 경우 [`docs/학습가이드.md`](docs/학습가이드.md) 에 두 데이터의 차이, 분석 순서의 근거, 실행 순서와 성공 확인 기준, 판단이 갈린 네 지점, 자기 점검 문답을 정리해 두었다. 막혔던 지점과 조치는 [`docs/트러블슈팅.md`](docs/트러블슈팅.md), 판단 근거 문답은 [`docs/analysis_notes.md`](docs/analysis_notes.md) 에 있다.

기준과 판단 기록: [`SPEC.md`](SPEC.md) (목표·기준값·규칙 6개·검증 기준 8개) · [`DECISIONS.md`](DECISIONS.md) (판단 기록 11건). 두 문서는 분석이 끝난 뒤 코드와 `docs/analysis_notes.md` 에서 모아 정리한 사후 문서.

환경은 [`requirements.lock.txt`](requirements.lock.txt) 에 `==` 로 고정해 두었다(이 저장소의 결과를 낸 조합). 재실행 일치는 `repro_check.py` 로 확인한다 — 데이터 없이 되는 범위는 CI 에서 매 커밋, 분석 7단계를 두 번 돌리는 전체 확인은 `python repro_check.py --full --write-report` (원본 데이터와 .venv 필요). 2026-12-06 실행에서 **결과 CSV 12개가 두 실행끼리, 그리고 커밋본과 바이트 단위로 일치**했다([`repro_report.md`](repro_report.md)).

## 작업 1 주요 결과

- QC 후 2,638개 세포를 9개 세포타입으로 annotation (T 3종, NK, B, 단핵구 2종, DC, 혈소판)
- Leiden 해상도는 여러 값을 비교해, 뚜렷한 마커 없이 쪼개지는 과분할을 피하는 0.5를 채택
- 단핵구 아형 차등발현에서 시퀀싱 깊이 차이로 인한 편향(DE 유전자 277개 → 깊이 맞춤 후 50개)을 발견하고 downsampling으로 보정
- classical 단핵구는 염증·항균(S100A8/A9, LYZ, CD14), non-classical 단핵구는 Fcγ 수용체 신호·interferon 반응(FCGR3A, IFITM1/2/3)이 특징

## 작업 2 주요 결과

- QC 후 2,683개 spot을 좌표 없이 클러스터링해 19개 공간 도메인을 식별 (피질 L1\~L6, 해마 3구역, 시상, 시상하부, 편도체, 줄무늬체, 백질, 뇌실, 수막)
- 인접한 spot이 같은 클러스터에 속하는 비율 0.724 (라벨을 무작위로 섞었을 때 0.064) → 발현만으로 조직 구조가 재현됨을 정량 확인
- Moran's I로 공간 변이 유전자 1,070개(I ≥ 0.3)를 선별. 상위 500개 SVG와 HVG의 겹침은 39%로, 두 기준이 서로 다른 유전자를 고른다는 것을 확인
- NNLS deconvolution으로 spot별 세포타입 조성을 추정. 가상 spot 검증에서 r = 0.989, 실제 데이터에서 피질 네 층 모두 해당 층의 흥분성 뉴런이 1위
- 실제 Visium의 적합도(R² 0.17)가 낮은 원인을 플랫폼 차이와 레퍼런스 범위(피질 한정)로 분석하고, 해석 가능한 영역을 피질·백질로 제한

## 환경

```
uv venv --python 3.12 .venv
uv pip install --python .venv\Scripts\python.exe scanpy anndata leidenalg igraph matplotlib seaborn squidpy gseapy
.venv\Scripts\python.exe 01_scrna_pbmc3k\step1_qc_norm_hvg.py   # 이후 step2 ~ step4 순서대로
```

데이터는 스크립트가 자동으로 내려받아 `data/`에 저장한다(저장소에는 포함하지 않는다).

## 데이터 없이 할 수 있는 검증

```bash
python check_numbers.py       # 세 README 의 숫자 ↔ results/ CSV 대조 (142개 항목)
python numbers_selftest.py    # 위 대조의 역방향 시험 (27가지)
```

분석 스크립트는 데이터 내려받기와 scanpy·squidpy 설치가 필요하지만, 위 두 도구는 표준 라이브러리만 쓴다.

`check_numbers.py` 는 결과 CSV 를 다시 집계해 문서와 맞춰 본다. 작업 1 은 세포 수 합·세포타입 수·클러스터 표의 세포 수와 비율, 깊이 보정 전후 DE 유전자 수(문서에 적힌 기준 — |log2FC| ≥ 1, 보정 p < 0.05, 한쪽에서 10% 이상 발현 — 으로 CSV 에서 다시 센다), 방향 치우침 89%, GO 유의 term 수, GSEA 최상위 경로와 NES, NK 소집단 표. 작업 2 는 spot 수 합·도메인 수, 공간 응집도와 무작위 기대, I ≥ 0.3 선별 수와 비율, FDR 유의 수, 상위 500 SVG·HVG 겹침 194개, η² < 0.5 통과 827개, 도메인별 적합도 R² 중앙값, 피질 네 층의 1위 세포타입. 문서의 0.724 는 인접 spot 쌍 전체에서 센 값이고 CSV 는 클러스터별 값이라 가중 방식 차이로 0.003 가량 벌어지므로, 그 폭 안에서 같다고 본다.

`numbers_selftest.py` 는 파일을 임시 폴더로 복사해 27가지로 일부러 어긋나게 바꾸고(문서 수치, 경계값에 걸친 CSV 한 줄, 도메인 삭제 등) 위 대조가 보고하는지 본다. 25가지가 보고되고, 남은 2가지는 근거를 적어 뒀다 — 클러스터 마커 목록과 deconvolution signature 는 문서가 수치로 인용하지 않는 목록·중간 산출물이라 대조할 상대가 없다.
