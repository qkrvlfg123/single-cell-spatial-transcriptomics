"""`check_numbers.py` 의 역방향 시험.

실행:  python numbers_selftest.py      (저장소 루트에서. 데이터·패키지 설치 불필요)

대조 도구가 "전부 일치"를 출력한다는 사실만으로는 그 도구가 무엇을 실제로 막고 있는지
알 수 없다. 이 스크립트는 저장소 파일을 임시 폴더로 복사해 한 곳씩 일부러 어긋나게
바꾸고, 대조 도구를 그대로 돌려 어긋남이 보고되는지 확인한다.

보고되지 않는 변경은 대조가 덮지 못하는 범위이므로 근거와 함께 표에 남긴다.
원본 파일은 바꾸지 않는다. 각 사례는 임시 폴더에서만 적용된다.
"""
from pathlib import Path
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


# ── 바꾸는 방법 ──────────────────────────────────────────────────────

def patch(tmp, rel, old, new):
    path = Path(tmp) / rel
    src = path.read_text(encoding="utf-8")
    assert src.count(old) == 1, f"{rel}: 바꿀 대상이 1개가 아니다 ({src.count(old)}개)"
    path.write_text(src.replace(old, new), encoding="utf-8", newline="")


def edit_csv(tmp, rel, fn):
    path = Path(tmp) / rel
    with open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        fields, data = reader.fieldnames, list(reader)
    fn(data)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(data)


def drop_csv_row(tmp, rel, pred):
    def fix(data):
        for row in list(data):
            if pred(row):
                data.remove(row)
                return
        raise AssertionError(f"{rel}: 지울 줄을 찾지 못했다")
    edit_csv(tmp, rel, fix)


# 작업 1
def m_root_cells(tmp):
    """루트 README 의 세포 수를 2,638 에서 2,600 으로 바꾼다(핵심 결과 문장)."""
    patch(tmp, "README.md", "QC 후 PBMC3k 2,638세포를", "QC 후 PBMC3k 2,600세포를")


def m_cluster_row(tmp):
    """클러스터 표의 세포 수 한 칸을 바꾼다."""
    patch(tmp, "01_scrna_pbmc3k/README.md", "| 4 | B | 344 (13.0) |", "| 4 | B | 350 (13.0) |")


def m_composition_csv(tmp):
    """구성 CSV 의 비율 한 칸을 세포 수와 어긋나게 바꾼다."""
    def fix(data):
        data[0]["pct"] = str(round(float(data[0]["pct"]) + 2, 1))
    edit_csv(tmp, "01_scrna_pbmc3k/results/cell_type_composition.csv", fix)


def m_de_threshold_row(tmp):
    """보정 후 DE 목록에서 기준을 넘는 유전자 한 줄의 log2FC 를 1 아래로 내린다."""
    def fix(data):
        for row in data:
            if float(row["log2FC"]) >= 1 and float(row["pvals_adj"]) < 0.05:
                row["log2FC"] = "0.5"
                return
        raise AssertionError("기준을 넘는 줄을 찾지 못했다")
    edit_csv(tmp, "01_scrna_pbmc3k/results/de_fcgr3a_vs_cd14_mono.csv", fix)


def m_de_doc_count(tmp):
    """문서의 DE 유전자 수를 277 → 50 에서 277 → 60 으로 바꾼다."""
    patch(tmp, "01_scrna_pbmc3k/README.md", "277 → 50개로 줄었고", "277 → 60개로 줄었고")


def m_gsea_nes(tmp):
    """GSEA 최상위 경로의 NES 를 다른 경로보다 낮게 만든다."""
    def fix(data):
        for row in data:
            if row["Term"] == "Interferon Alpha Response":
                row["NES"] = "0.5"
                return
        raise AssertionError("Interferon Alpha Response 줄을 찾지 못했다")
    edit_csv(tmp, "01_scrna_pbmc3k/results/gsea_hallmark.csv", fix)


def m_go_term_count(tmp):
    """유의한 GO term 한 줄의 보정 p 를 0.05 위로 올린다."""
    def fix(data):
        for row in data:
            if float(row["Adjusted P-value"]) < 0.05:
                row["Adjusted P-value"] = "0.2"
                return
        raise AssertionError("유의한 term 을 찾지 못했다")
    edit_csv(tmp, "01_scrna_pbmc3k/results/enrich_GO_BP_up_CD14.csv", fix)


def m_nk_subset_value(tmp):
    """NK 소집단 CSV 의 발현 비율 한 칸을 바꾼다."""
    def fix(data):
        data[0]["subset (n=14)"] = "50.0"
    edit_csv(tmp, "01_scrna_pbmc3k/results/nk_subset_pct_expressing.csv", fix)


# 작업 2
def m_domain_spots(tmp):
    """도메인 표의 spot 수 한 칸을 바꾼다."""
    def fix(data):
        data[0]["n_spots"] = str(int(data[0]["n_spots"]) + 40)
    edit_csv(tmp, "02_spatial_visium/results/domain_summary.csv", fix)


def m_domain_dropped(tmp):
    """도메인 한 줄을 지운다(19개 → 18개)."""
    drop_csv_row(tmp, "02_spatial_visium/results/domain_summary.csv",
                 lambda r: r["domain"] == "Cortex L1")


def m_coherence(tmp):
    """공간 응집도 CSV 의 값 하나를 크게 바꾼다."""
    def fix(data):
        data[0]["same_cluster_neighbor_frac"] = "0.1"
    edit_csv(tmp, "02_spatial_visium/results/cluster_spatial_coherence.csv", fix)


def m_coherence_doc(tmp):
    """문서의 응집도를 0.724 에서 0.800 으로 바꾼다."""
    patch(tmp, "02_spatial_visium/README.md", "| 관측 | **0.724** |", "| 관측 | **0.800** |")


def m_svg_threshold(tmp):
    """I >= 0.3 인 유전자 한 줄의 I 를 기준 아래로 내린다."""
    def fix(data):
        for row in data:
            if float(row["I"]) >= 0.3:
                row["I"] = "0.1"
                return
        raise AssertionError("I >= 0.3 인 줄을 찾지 못했다")
    edit_csv(tmp, "02_spatial_visium/results/svg_moran_all.csv", fix)


def m_hvg_rank(tmp):
    """상위 500 HVG 한 줄의 순위를 500 밖으로 밀어 겹침 수를 바꾼다."""
    def fix(data):
        for row in data:
            if row["hvg_rank"] not in ("", None) and float(row["hvg_rank"]) <= 500:
                row["hvg_rank"] = "9000"
                return
        raise AssertionError("상위 500 HVG 줄을 찾지 못했다")
    edit_csv(tmp, "02_spatial_visium/results/svg_moran_all.csv", fix)


def m_eta2(tmp):
    """η² < 0.5 인 줄 하나를 0.5 위로 올린다."""
    def fix(data):
        for row in data:
            if (float(row["I"]) >= 0.3 and row["domain_eta2"] not in ("", None)
                    and float(row["domain_eta2"]) < 0.5):
                row["domain_eta2"] = "0.9"
                return
        raise AssertionError("조건에 맞는 줄을 찾지 못했다")
    edit_csv(tmp, "02_spatial_visium/results/svg_moran_all.csv", fix)


def m_deconv_r2(tmp):
    """도메인별 적합도 R² 를 모두 올려 중앙값을 바꾼다."""
    def fix(data):
        for row in data:
            row["deconv_r2"] = str(round(float(row["deconv_r2"]) + 0.1, 3))
    edit_csv(tmp, "02_spatial_visium/results/deconv_fit_r2_by_domain.csv", fix)


def m_layer_top(tmp):
    """피질 L4 도메인에서 1위 세포타입이 바뀌도록 조성을 바꾼다."""
    def fix(data):
        for row in data:
            if row["domain"] == "Cortex L4":
                row["L4"] = "0.05"
                return
        raise AssertionError("Cortex L4 줄을 찾지 못했다")
    edit_csv(tmp, "02_spatial_visium/results/deconv_mean_proportion_by_domain.csv", fix)


def m_synthetic_r(tmp):
    """가상 spot 검증의 세포타입별 r 을 모두 낮춰 문서의 통합 r 과 어긋나게 한다."""
    def fix(data):
        for row in data:
            row["pearson_r"] = str(round(float(row["pearson_r"]) - 0.3, 3))
    edit_csv(tmp, "02_spatial_visium/results/deconv_synthetic_validation.csv", fix)


def m_markers_csv(tmp):
    """클러스터 마커 목록(상위 25개)의 한 줄을 바꾼다."""
    def fix(data):
        first = list(data[0])
        data[0][first[0]] = "바꾼값"
    edit_csv(tmp, "01_scrna_pbmc3k/results/cluster_markers_top25.csv", fix)


def m_deconv_signature(tmp):
    """deconvolution signature 의 한 값을 바꾼다."""
    def fix(data):
        col = [c for c in data[0] if c][1]
        data[0][col] = "999"
    edit_csv(tmp, "02_spatial_visium/results/deconv_signature_cp10k.csv", fix)


def m_viz_de_count(tmp):
    """시각화 보고서의 DE 유전자 수를 50 -> 60 으로 바꾼다."""
    patch(tmp, "docs/시각화보고서.md", "277개가 50개로 줄어듦", "277개가 60개로 줄어듦")


def m_viz_domains(tmp):
    """시각화 보고서의 공간 도메인 수를 19 -> 18 로 바꾼다."""
    patch(tmp, "docs/시각화보고서.md", "공간 도메인 19개", "공간 도메인 18개")


def m_viz_umi(tmp):
    """시각화 보고서의 UMI 중앙값을 01 README 에 없는 값으로 바꾼다."""
    patch(tmp, "docs/시각화보고서.md", "UMI 중앙값이 3,756", "UMI 중앙값이 3,999")


def m_viz_figure_dropped(tmp):
    """그림 한 장을 보고서에서 뺀다. 장수 대조가 잡아야 한다."""
    patch(tmp, "docs/시각화보고서.md",
          "![21](../02_spatial_visium/figures/21_deconv_fit_r2_spatial.png)", "")


# (ID, 바꾼 내용, 적용 함수, 기대)
def _shift(tmp, rel, pattern, delta):
    """문서에서 pattern 이 잡은 수에 delta 를 더한다. 숫자를 적어 두지 않으므로
    시험 수가 늘어도 이 사례가 낡지 않는다."""
    path = Path(tmp) / rel
    text = path.read_text(encoding="utf-8")
    # 잡은 자리에서 바꾼다. text.replace(숫자) 로 하면 문서 앞쪽의 같은 숫자를
    # 바꿔 버려 정작 시험 수는 그대로 남는다(실제로 그랬다).
    hits = list(re.finditer(pattern, text))
    assert len(hits) == 1, f"{rel}: {pattern} 이 {len(hits)}군데 걸린다"
    s, e = hits[0].span(1)
    path.write_text(text[:s] + str(int(hits[0].group(1)) + delta) + text[e:],
                    encoding="utf-8", newline="")


def m_doc_case_total(tmp):
    """문서가 적은 역방향 시험 수를 늘린다. 사례를 더하고 문서를 안 고치는 상황이다."""
    _shift(tmp, "README.md", r"(\d+)가지로 일부러", 7)


def m_doc_case_caught(tmp):
    """문서가 적은 탐지 수를 줄인다."""
    _shift(tmp, "SPEC.md", r"(\d+)가지 탐지", -5)


def m_doc_case_sentence_gone(tmp):
    """시험 수를 적는 문장에서 숫자를 지운다. 대조가 아무것도 보지 못한 채
    통과하면 안 된다 - 검사가 0개 돌고 통과하는 구멍이다."""
    for rel in ["README.md", "SPEC.md"]:
        path = Path(tmp) / rel
        text = path.read_text(encoding="utf-8")
        path.write_text(re.sub(r"\d+가지", "여러 가지", text),
                        encoding="utf-8", newline="")


CASES = [
    ("S01", "루트 README 의 세포 수", m_root_cells, "잡힘"),
    ("S02", "클러스터 표의 세포 수", m_cluster_row, "잡힘"),
    ("S03", "구성 CSV 의 비율", m_composition_csv, "잡힘"),
    ("S04", "DE 기준을 넘는 줄의 log2FC", m_de_threshold_row, "잡힘"),
    ("S05", "문서의 DE 유전자 수", m_de_doc_count, "잡힘"),
    ("S06", "GSEA 최상위 경로의 NES", m_gsea_nes, "잡힘"),
    ("S07", "유의한 GO term 한 줄", m_go_term_count, "잡힘"),
    ("S08", "NK 소집단 발현 비율", m_nk_subset_value, "잡힘"),
    ("S09", "도메인 표의 spot 수", m_domain_spots, "잡힘"),
    ("S10", "도메인 한 줄 삭제", m_domain_dropped, "잡힘"),
    ("S11", "공간 응집도 CSV 값", m_coherence, "잡힘"),
    ("S12", "문서의 공간 응집도", m_coherence_doc, "잡힘"),
    ("S13", "I >= 0.3 경계의 한 줄", m_svg_threshold, "잡힘"),
    ("S14", "상위 500 HVG 한 줄", m_hvg_rank, "잡힘"),
    ("S15", "η² 기준 경계의 한 줄", m_eta2, "잡힘"),
    ("S16", "도메인별 적합도 R²", m_deconv_r2, "잡힘"),
    ("S17", "피질 L4 의 조성(1위 바뀜)", m_layer_top, "잡힘"),
    ("S18", "가상 spot 검증의 r", m_synthetic_r, "잡힘"),
    ("S19", "클러스터 마커 목록의 한 줄", m_markers_csv, "덮이지 않음"),
    ("S20", "deconvolution signature 의 한 값", m_deconv_signature, "덮이지 않음"),
    ("S21", "시각화 보고서의 DE 유전자 수", m_viz_de_count, "잡힘"),
    ("S22", "시각화 보고서의 공간 도메인 수", m_viz_domains, "잡힘"),
    ("S23", "시각화 보고서의 UMI 중앙값", m_viz_umi, "잡힘"),
    ("S24", "시각화 보고서에서 그림 한 장 삭제", m_viz_figure_dropped, "잡힘"),
    ("S25", "문서가 적은 역방향 시험 수", m_doc_case_total, "잡힘"),
    ("S26", "문서가 적은 탐지 수", m_doc_case_caught, "잡힘"),
    ("S27", "시험 수를 적는 문장이 사라짐", m_doc_case_sentence_gone, "잡힘"),
]

# 기대를 "덮이지 않음" 으로 둔 두 사례의 근거.
#
# S19 (클러스터 마커 목록) - 문서가 숫자로 인용하지 않는 목록.
#   `cluster_markers_top25.csv` 는 클러스터별 상위 25개 유전자 목록이고, README 는 그중
#   일부를 골라 설명에 쓴다(유전자 이름과 발현 비율은 본문 문장에 녹아 있다). 목록 전체를
#   문서와 맞춰 보는 검사는 선별이 바뀔 때마다 깨지므로 넣지 않았다. 대신 구성 비율·
#   NK 소집단 표처럼 표로 정리된 수치만 대조한다.
#
# S20 (deconvolution signature) - 중간 산출물.
#   세포타입별 평균 발현(cp10k) 행렬이고, 문서에 수치가 실리지 않는다. 다시 계산하려면
#   레퍼런스 단일세포 데이터가 필요하다(저장소에 없다). 이 행렬이 바뀌면 조성·R²·가상 spot
#   검증 값이 함께 바뀌어야 하지만, 그 연결을 검사하려면 NNLS 를 다시 돌려야 한다.


# ── 실행 ────────────────────────────────────────────────────────────

def repo_files():
    # core.quotepath=off: 이것이 없으면 git 이 한글 파일 이름을 "docs/\\354..." 처럼
    # 따옴표로 감싸 돌려준다. 그 이름은 실제 파일과 맞지 않아 복사에서 조용히 빠지고,
    # 그 파일을 건드리는 사례는 "바꿀 것이 없어" 통과한 것처럼 보인다.
    r = subprocess.run(["git", "-C", str(ROOT), "-c", "core.quotepath=off",
                        "ls-files", "--cached", "--others", "--exclude-standard"],
                       capture_output=True, text=True, encoding="utf-8")
    if r.returncode == 0 and r.stdout.strip():
        return [f for f in r.stdout.splitlines() if f.strip()]
    skip = {".git", "__pycache__", ".venv", "data", "figures"}
    out = []
    for base, dirs, files in os.walk(ROOT):
        dirs[:] = [d for d in dirs if d not in skip]
        for f in files:
            out.append(os.path.relpath(os.path.join(base, f), ROOT).replace("\\", "/"))
    return out


def make_copy(files):
    tmp = tempfile.mkdtemp(prefix="sc_selftest_")
    for rel in files:
        src = ROOT / rel
        if not src.is_file():
            if rel.endswith((".md", ".py", ".csv")):
                sys.exit(f"복사할 파일이 없다: {rel} (이름이 깨졌는지 확인할 것)")
            continue
        dst = Path(tmp) / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
    return tmp


def run_check(tmp):
    env = dict(os.environ)
    env["PYTHONIOENCODING"] = "utf-8"
    r = subprocess.run([sys.executable, str(Path(tmp) / "check_numbers.py")],
                       cwd=tmp, env=env, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", timeout=600)
    return r.returncode, r.stdout + r.stderr


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    files = repo_files()
    base = make_copy(files)
    try:
        rc, out = run_check(base)
        if rc != 0:
            print("바꾸지 않은 상태에서 이미 어긋남이 보고된다:")
            print(out[-1500:])
            return 1
    finally:
        shutil.rmtree(base, ignore_errors=True)

    rows_out = []
    for cid, desc, mutate, expect in CASES:
        tmp = make_copy(files)
        try:
            mutate(tmp)
            rc, out = run_check(tmp)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        first = next((ln.strip(" -") for ln in out.splitlines() if ln.startswith("  - ")), "")
        rows_out.append((cid, desc, expect, "잡힘" if rc else "덮이지 않음", first[:52] or "-"))

    width = max(len(d) for _, d, *_ in rows_out)
    print("대조 도구 역방향 시험: 일부러 어긋나게 바꿨을 때의 결과\n")
    print(f"{'ID':4s} {'바꾼 내용':{width}s} {'기대':10s} {'관측':10s} 첫 보고 내용")
    for cid, desc, expect, got, first in rows_out:
        print(f"{cid:4s} {desc:{width}s} {expect:10s} {got:10s} {first}")

    wrong = [r for r in rows_out if r[2] != r[3]]
    caught = sum(1 for r in rows_out if r[3] == "잡힘")
    print(f"\n{len(rows_out)}개 중 {caught}개를 대조가 잡아냈다. 기대와 다른 사례 {len(wrong)}개.")
    for cid, desc, expect, got, _ in wrong:
        print(f"  - {cid} {desc}: 기대 {expect}, 관측 {got}")
    return 1 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
