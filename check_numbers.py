"""문서에 적힌 숫자가 저장된 결과 CSV 와 맞는지 대조.

실행:  python check_numbers.py      (저장소 루트에서. 데이터·패키지 설치 불필요)

분석 스크립트(`01_*/step*.py`, `02_*/step*.py`)는 원본 데이터를 내려받아야 돌아가고,
scanpy·squidpy 설치도 필요하다. 그래서 데이터 없이 확인할 수 있는 것만 여기서 본다 —
세 README 의 숫자가 `results/` 의 CSV 에서 그대로 나오는지, CSV 끼리 앞뒤가 맞는지.

표준 라이브러리만 쓴다.

검사 묶음
1. 작업 1(scRNA-seq)  세포 수 합·세포타입 수·구성 비율, 깊이 보정 전후 DE 유전자 수와
                       방향 치우침(문서에 적힌 기준으로 CSV 에서 다시 세어 본다),
                       GO·GSEA 유의 term 수와 대표 값, NK 아집단 발현 비율
2. 작업 2(Visium)     spot 수 합·도메인 수, 공간 응집도와 무작위 기대, Moran's I 선별 수와
                       비율, 상위 500 SVG·HVG 겹침, η² 기준 통과 수, deconvolution 검증 값과
                       피질 층별 1위 세포타입
3. 공통               문서 사이에 같은 수치가 어긋나지 않는지(루트 README 와 폴더 README)

종료 코드 0 이면 전부 일치, 1 이면 어긋난 항목을 출력한다.
"""
from pathlib import Path
import csv
import re
import statistics as stat
import sys

ROOT = Path(__file__).resolve().parent
SC = ROOT / "01_scrna_pbmc3k"
SP = ROOT / "02_spatial_visium"

bad = []
checks = 0


def ok(cond, msg):
    global checks
    checks += 1
    if not cond:
        bad.append(msg)


def num(text):
    s = str(text)
    try:
        return float(s)
    except ValueError:
        return float(re.sub(r"[^0-9.\-]", "", s.replace(",", "")))


def near(a, b, tol):
    return abs(num(a) - num(b)) <= tol


def rows(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def de_counts(path):
    """문서에 적힌 기준으로 DE 유전자를 다시 센다.

    기준(01_scrna_pbmc3k/README.md): |log2FC| >= 1, adjusted p < 0.05,
    한쪽 집단에서 10% 이상 발현.
    """
    up_a, up_b = set(), set()
    for r in rows(path):
        lfc, padj = num(r["log2FC"]), num(r["pvals_adj"])
        pa, pb = num(r["pct_fcgr3a"]), num(r["pct_cd14"])
        if abs(lfc) < 1 or padj >= 0.05 or max(pa, pb) < 0.10:
            continue
        (up_a if lfc > 0 else up_b).add(r["gene"])
    return up_a, up_b


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    root_doc = (ROOT / "README.md").read_text(encoding="utf-8")
    sc_doc = (SC / "README.md").read_text(encoding="utf-8")
    sp_doc = (SP / "README.md").read_text(encoding="utf-8")

    def every(doc, name, pattern, wants, tol, label):
        hits = re.findall(pattern, doc)
        ok(bool(hits), f"{name} 에서 {label} 문장을 찾지 못했다")
        for hit in hits:
            got = hit if isinstance(hit, tuple) else (hit,)
            for g, w in zip(got, wants):
                if w is None:
                    continue
                ok(near(g, w, tol), f"{name} {label}: {g} != 결과 {w}")

    # ── 1. 작업 1 (scRNA-seq) ───────────────────────────────────────
    comp = rows(SC / "results/cell_type_composition.csv")
    n_cells = sum(int(r["n_cells"]) for r in comp)
    n_types = len({r["cell_type"] for r in comp})
    ok(n_types == len(comp), "세포타입 이름이 중복된 줄이 있다")
    for r in comp:
        ok(near(r["pct"], int(r["n_cells"]) / n_cells * 100, 0.06),
           f"{r['cell_type']}: 구성 비율 {r['pct']} != {r['n_cells']}/{n_cells}")

    before_a, before_b = de_counts(SC / "results/de_mono_naive_depth_biased.csv")
    after_a, after_b = de_counts(SC / "results/de_fcgr3a_vs_cd14_mono.csv")
    share_before = len(before_a) / (len(before_a) + len(before_b))
    overlap = len(after_a & before_a)

    every(sc_doc, "01 README", r"\| 보정 전 \| ([\d,]+) \| (\d+) \| (\d+) \| \*{0,2}(\d+)%",
          [None, len(before_a), len(before_b), share_before * 100], 0.6,
          "보정 전 DE 유전자 수와 방향 치우침")
    every(sc_doc, "01 README", r"(\d+) → (\d+)개로 줄었고\(그중 (\d+)개는",
          [len(before_a), len(after_a), overlap], 0.001, "보정 전후 DE 유전자 수")
    every(sc_doc, "01 README", r"CD14\+ ↑는 (\d+) → (\d+)개",
          [len(before_b), len(after_b)], 0.001, "CD14 방향 DE 유전자 수")
    every(root_doc, "루트 README", r"DE 유전자 (\d+)개 → (\d+)개",
          [len(before_a), len(after_a)], 0.001, "DE 유전자 수")
    every(root_doc, "루트 README", r"QC 후 PBMC3k ([\d,]+)세포를 (\d+)개 세포타입",
          [n_cells, n_types], 0.001, "세포 수와 세포타입 수")
    every(root_doc, "루트 README", r"QC 후 ([\d,]+)개 세포를 (\d+)개 세포타입",
          [n_cells, n_types], 0.001, "세포 수와 세포타입 수(작업 1 요약)")

    gsea = rows(SC / "results/gsea_hallmark.csv")
    top = max(gsea, key=lambda r: num(r["NES"]))
    ok(top["Term"] == "Interferon Alpha Response",
       f"GSEA 에서 NES 가 가장 높은 경로가 {top['Term']} 이다")
    every(sc_doc, "01 README", r"가장 강하게 치우쳤다\(NES \+([\d.]+)", [num(top["NES"])], 0.006,
          "GSEA 최상위 NES")
    ok(num(top["FDR q-val"]) < 0.001, f"최상위 경로의 FDR {top['FDR q-val']} 이 0.001 이상이다")
    ok(all(num(r["NES"]) > 0 for r in gsea if num(r["FDR q-val"]) < 0.25),
       "FDR < 0.25 인 경로 가운데 NES 가 음수인 것이 있다(문서는 모두 양수라고 적었다)")

    for side, path in (("CD14", "enrich_GO_BP_up_CD14.csv"),
                       ("FCGR3A", "enrich_GO_BP_up_FCGR3A.csv")):
        terms = rows(SC / "results" / path)
        sig = [r for r in terms if num(r["Adjusted P-value"]) < 0.05]
        ok(len(terms) >= len(sig), f"{side} GO 결과 집계가 어긋난다")
        every(sc_doc, "01 README", rf"\| {side}\+ ↑[^|]*\| (\d+) \|", [len(sig)], 0.001,
              f"{side} 방향 유의 GO term 수")

    # 클러스터 표(3-1): 세포 수와 구성 비율을 CSV 와 줄 단위로 대조
    cl_rows = re.findall(r"^\| (\d) \| ([^|]+?) \| ([\d,]+) \(([\d.]+)\) \|", sc_doc, re.M)
    ok(len(cl_rows) == len(comp), f"01 README 클러스터 표에서 {len(comp)}줄을 찾지 못했다 ({len(cl_rows)}줄)")
    by_cluster = {r["leiden"]: r for r in comp}
    for cl, name, n, pct in cl_rows:
        src = by_cluster.get(cl)
        ok(src is not None, f"01 README 클러스터 {cl} 이 CSV 에 없다")
        if src is None:
            continue
        ok(name.strip() == src["cell_type"],
           f"클러스터 {cl}: 세포타입 이름 {name.strip()} != {src['cell_type']}")
        ok(near(n, src["n_cells"], 0.001) and near(pct, src["pct"], 0.06),
           f"클러스터 {cl}: 세포 수·비율 {n}({pct}) != {src['n_cells']}({src['pct']})")

    # NK 소집단 표(3-3): 발현 세포 비율을 CSV 와 줄 단위로 대조
    nk = rows(SC / "results/nk_subset_pct_expressing.csv")
    key = list(nk[0])[0]
    nk_by_gene = {r[key]: r for r in nk}
    main_col = [c for c in nk[0] if c and c.startswith("main")][0]
    sub_col = [c for c in nk[0] if c and "subset" in c][0]
    nk_rows = re.findall(r"^\| ([A-Z][A-Z0-9]*)(?: \([^)]*\))? \| (\d+) \| (\d+) \|", sc_doc, re.M)
    ok(len(nk_rows) >= 8, f"01 README NK 소집단 표에서 8줄 이상을 찾지 못했다 ({len(nk_rows)}줄)")
    for gene, main_pct, sub_pct in nk_rows:
        src = nk_by_gene.get(gene)
        ok(src is not None, f"NK 소집단 표의 {gene} 가 CSV 에 없다")
        if src is None:
            continue
        ok(near(main_pct, src[main_col], 0.6) and near(sub_pct, src[sub_col], 0.6),
           f"NK 소집단 {gene}: README {main_pct}/{sub_pct} != CSV {src[main_col]}/{src[sub_col]}")
    every(sc_doc, "01 README", r"NK 본체 \(n=(\d+)\) \| 소집단 \(n=(\d+)\)",
          [num(nk_by_gene["n_cells"][main_col]), num(nk_by_gene["n_cells"][sub_col])], 0.001,
          "NK 본체·소집단 세포 수")
    nk_total = next((r for r in comp if r["cell_type"] == "NK"), None)
    ok(nk_total is not None and
       num(nk_by_gene["n_cells"][main_col]) + num(nk_by_gene["n_cells"][sub_col])
       == num(nk_total["n_cells"]),
       "NK 본체 + 소집단 세포 수가 NK 클러스터 전체와 다르다")

    # ── 2. 작업 2 (Visium) ─────────────────────────────────────────
    dom = rows(SP / "results/domain_summary.csv")
    n_spots = sum(int(r["n_spots"]) for r in dom)
    n_dom = len({r["domain"] for r in dom})
    ok(n_dom == len(dom), "도메인 이름이 중복된 줄이 있다")
    every(root_doc, "루트 README", r"Visium 마우스 뇌 ([\d,]+) spot을 좌표 없이 (\d+)개 공간 도메인",
          [n_spots, n_dom], 0.001, "spot 수와 도메인 수")
    every(root_doc, "루트 README", r"QC 후 ([\d,]+)개 spot을 좌표 없이 클러스터링해 (\d+)개",
          [n_spots, n_dom], 0.001, "spot 수와 도메인 수(작업 2 요약)")

    coh = rows(SP / "results/cluster_spatial_coherence.csv")
    ok(sum(int(r["n_spots"]) for r in coh) == n_spots,
       "응집도 표의 spot 합이 도메인 표와 다르다")
    w_obs = sum(num(r["same_cluster_neighbor_frac"]) * int(r["n_spots"]) for r in coh) / n_spots
    w_exp = sum(num(r["expected_by_chance"]) * int(r["n_spots"]) for r in coh) / n_spots
    # 문서의 0.724 는 인접 spot 쌍 전체에서 센 값이고, 여기서는 클러스터별 값을 spot 수로
    # 가중해 다시 만든다. 쌍 단위와 spot 단위의 가중이 달라 0.003 가량 차이가 남는다.
    every(root_doc, "루트 README", r"인접 spot이 같은 클러스터일 비율 ([\d.]+), 라벨 무작위 ([\d.]+)",
          [w_obs, w_exp], 0.005, "공간 응집도와 무작위 기대")
    every(sp_doc, "02 README", r"\| 관측 \| \*{0,2}([\d.]+)\*{0,2} \|", [w_obs], 0.005, "공간 응집도")
    every(sp_doc, "02 README", r"무작위로 섞었을 때 \(200회\) \| 평균 ([\d.]+), 최대 ([\d.]+)",
          [w_exp, None], 0.005, "무작위 기대 응집도")

    # 02 README 의 도메인 표. 12개 도메인의 spot 수가 CSV 에 그대로 있는데 대조하지
    # 않아, README 쪽이 틀어져도 아무 검사가 잡지 못했다. 2026-12-06 에 넣었다.
    dom_by_name = {r["domain"]: r for r in dom}
    dom_rows = re.findall(r"^\| ([A-Za-z][A-Za-z0-9 /()]*?) \| (\d+) \| [^|]+\|", sp_doc, re.M)
    hit = 0
    for name, n in dom_rows:
        src = dom_by_name.get(name.strip())
        if src is None:
            continue
        hit += 1
        ok(int(n) == int(src["n_spots"]),
           f"02 README 도메인 표 {name}: spot {n} != CSV {src['n_spots']}")
    ok(hit >= 10, f"02 README 도메인 표에서 CSV 와 맞춰 본 줄이 {hit}개뿐이다")
    every(sp_doc, "02 README", r"\| 통과 \| \*{0,2}([\d,]+)\*{0,2} \|",
          [n_spots], 0.001, "QC 통과 spot 수")

    svg = rows(SP / "results/svg_moran_all.csv")
    n_genes = len(svg)
    strong = [r for r in svg if num(r["I"]) >= 0.3]
    fdr_sig = [r for r in svg if num(r["pval_sim_fdr_bh"]) < 0.05]
    eta_low = [r for r in strong if r["domain_eta2"] not in ("", None) and num(r["domain_eta2"]) < 0.5]
    every(sp_doc, "02 README", r"\*{0,2}I ≥ 0\.3: ([\d,]+)개\*{0,2} \(([\d.]+)%\)",
          [len(strong), len(strong) / n_genes * 100], 0.06, "I >= 0.3 유전자 수와 비율")
    every(sp_doc, "02 README", r"순열 검정 FDR < 0\.05: ([\d,]+)개 \((\d+)%\)",
          [len(fdr_sig), len(fdr_sig) / n_genes * 100], 0.6, "FDR 유의 유전자 수와 비율")
    every(sp_doc, "02 README", r"I ≥ 0\.3인 ([\d,]+)개 중 ([\d,]+)개가 η² < 0\.5",
          [len(strong), len(eta_low)], 0.001, "η² 기준 통과 수")
    every(root_doc, "루트 README", r"공간 변이 유전자 ([\d,]+)개\(I ≥ 0\.3\)", [len(strong)], 0.001,
          "SVG 수")

    top_svg = {r["gene"] for r in sorted(svg, key=lambda r: -num(r["I"]))[:500]}
    top_hvg = {r["gene"] for r in svg
               if r["hvg_rank"] not in ("", None) and num(r["hvg_rank"]) <= 500}
    inter = len(top_svg & top_hvg)
    every(sp_doc, "02 README", r"상위 500개 SVG와 상위 500개 HVG의 겹침은 \*{0,2}([\d,]+)개\*{0,2}\((\d+)%\)",
          [inter, inter / 500 * 100], 0.6, "상위 500 SVG·HVG 겹침")
    every(root_doc, "루트 README", r"상위 500개 SVG와 HVG의 겹침은 (\d+)%", [inter / 500 * 100], 0.6,
          "상위 500 SVG·HVG 겹침 비율")

    syn = rows(SP / "results/deconv_synthetic_validation.csv")
    r_vals = [num(r["pearson_r"]) for r in syn]
    every(sp_doc, "02 README", r"세포타입별 r \| ([\d.]+) \\~ ([\d.]+) \|",
          [min(r_vals), max(r_vals)], 0.006, "세포타입별 r 범위")
    # 문서의 0.989 는 모든 (가상 spot × 세포타입) 쌍을 모아 계산한 값이다. CSV 에는 세포타입별
    # 값만 있어 같은 수를 다시 만들 수 없으므로, 세포타입별 값의 범위 안에 있는지만 본다.
    pooled = re.findall(r"참값 vs 추정 비율 Pearson r \| \*{0,2}([\d.]+)", sp_doc)
    ok(len(pooled) == 1, "02 README 에서 통합 Pearson r 줄을 찾지 못했다")
    for v in pooled:
        ok(min(r_vals) - 0.005 <= num(v) <= max(r_vals) + 0.005,
           f"통합 Pearson r {v} 이 세포타입별 범위 {min(r_vals)}~{max(r_vals)} 밖이다")
    every(root_doc, "루트 README", r"가상 spot 검증에서 r = ([\d.]+)", [num(pooled[0]) if pooled else None],
          0.001, "가상 spot 검증 r")

    # 02 README 상위 SVG 표의 Moran's I. CSV 에 있는데 대조하지 않았다.
    svg_by_gene = {r["gene"]: r for r in svg}
    svg_rows = re.findall(r"^\| ([A-Z][A-Za-z0-9]+) \| (0\.\d{3}) \| [^|]+\|", sp_doc, re.M)
    shit = 0
    for gene, iv in svg_rows:
        src = svg_by_gene.get(gene)
        if src is None:
            continue
        shit += 1
        ok(near(iv, num(src["I"]), 0.0006),
           f"02 README SVG 표 {gene}: I {iv} != CSV {src['I']}")
    ok(shit >= 6, f"02 README SVG 표에서 CSV 와 맞춰 본 줄이 {shit}개뿐이다")

    r2 = [num(r["deconv_r2"]) for r in rows(SP / "results/deconv_fit_r2_by_domain.csv")]
    every(sp_doc, "02 README", r"적합도 R²가 ([\d.]+)로 낮다", [stat.median(r2)], 0.006,
          "실제 데이터 적합도 R²(도메인 중앙값)")
    every(root_doc, "루트 README", r"적합도\(R² ([\d.]+)\)", [stat.median(r2)], 0.006,
          "실제 데이터 적합도 R²")

    prop = rows(SP / "results/deconv_mean_proportion_by_domain.csv")
    layer_top = {"Cortex L2/3": "L2-3 IT", "Cortex L4": "L4", "Cortex L5": "L5 PT",
                 "Cortex L6": "L6 CT"}
    for domain, want in layer_top.items():
        row = next((r for r in prop if r["domain"] == domain), None)
        ok(row is not None, f"조성 표에 {domain} 이 없다")
        if row is None:
            continue
        best = max(((k, num(v)) for k, v in row.items() if k != "domain"), key=lambda x: x[1])
        ok(best[0] == want,
           f"{domain}: 1위 세포타입이 {best[0]}({best[1]}) 이다. 문서는 {want} 로 적었다")
    l23 = next(r for r in prop if r["domain"] == "Cortex L2/3")
    every(sp_doc, "02 README", r"피질 L2/3 도메인도 L2/3 IT가 (\d+)%",
          [num(l23["L2-3 IT"]) * 100], 0.6, "피질 L2/3 의 L2/3 IT 비율")

    # ── 4. 시각화 보고서 (docs/시각화보고서.md) ─────────────────
    # 그림 설명은 수치를 사람이 옮겨 적는 자리라 가장 쉽게 어긋난다. 결과 CSV 에서 바로
    # 나오는 값은 CSV 와, README 에만 있는 값은 그 README 와 맞춘다.
    viz = (ROOT / "docs" / "시각화보고서.md").read_text(encoding="utf-8")
    every(viz, "시각화보고서", r"DE 유전자 (\d+)개가 (\d+)개로 줄어듦",
          [len(before_a), len(after_a)], 0.001, "깊이 보정 전후 DE 유전자 수")
    every(viz, "시각화보고서", r"세포타입 (\d+)종", [n_types], 0.001, "세포타입 수")
    every(viz, "시각화보고서", r"공간 도메인 (\d+)개", [n_dom], 0.001, "공간 도메인 수")

    # 01 README 에 있는 값(UMI 중앙값)과 02 README 에 있는 값(SVG·HVG 겹침)
    umi = re.search(r"UMI 중앙값이 ([\d,]+), CD14\+ 는 ([\d,]+)", viz)
    ok(umi is not None, "시각화보고서에 단핵구 UMI 중앙값 문장이 없다")
    if umi:
        for got in umi.groups():
            ok(got in sc_doc, f"시각화보고서의 UMI 중앙값 {got} 이 01 README 에 없다")
    lap = re.search(r"겹침이 (\d+)%", viz)
    ok(lap is not None, "시각화보고서에 SVG·HVG 겹침 문장이 없다")
    if lap:
        ok(lap.group(1) + "%" in sp_doc, f"겹침 {lap.group(1)}% 가 02 README 와 다르다")

    # 그림을 한 장도 빠뜨리지 않았는지 - 저장소의 PNG 수와 문서가 넣은 수를 센다
    n_fig1 = len(list((SC / "figures").glob("*.png")))
    n_fig2 = len(list((SP / "figures").glob("*.png")))
    every(viz, "시각화보고서", r"작업 1\(scRNA-seq\) (\d+)장, 작업 2\(Visium\) (\d+)장",
          [n_fig1, n_fig2], 0.001, "그림 장수")
    ok(viz.count("![") == n_fig1 + n_fig2,
       f"보고서가 넣은 그림 {viz.count(chr(33) + chr(91))}장이 저장소의 {n_fig1 + n_fig2}장과 다르다")

    # ── 시험 수가 문서와 맞는지 ──────────────────────────────────────
    # 사례를 더하면서 문서의 숫자를 같이 고치지 않으면 문서가 조용히 낡는다.
    # 줄 모양으로 세면 들여쓰기가 다른 파일에서 빗나가므로 구문으로 센다.
    #
    # 숫자가 문서 어딘가에 있기만 하면 통과하게 두지 않는다 - 다른 문장의 "3가지"
    # 같은 수에 우연히 걸려 넘어간다. 시험 수를 적는 문장만 골라 그 자리의 수를 본다.
    import ast as _ast
    _src = (ROOT / "numbers_selftest.py").read_text(encoding="utf-8")
    _cases = None
    for _node in _ast.parse(_src).body:
        if (isinstance(_node, _ast.Assign)
                and any(getattr(t, "id", "") == "CASES" for t in _node.targets)
                and isinstance(_node.value, (_ast.List, _ast.Tuple))):
            _cases = _node.value.elts
    ok(_cases is not None, "numbers_selftest.py 에서 CASES 를 찾지 못했다")
    _n_all = len(_cases or [])
    # 네 번째 칸이 기대값("잡힘" / "덮이지 않음")이다
    _n_caught = sum(1 for _c in (_cases or [])
                    if len(getattr(_c, "elts", [])) >= 4
                    and getattr(_c.elts[3], "value", None) == "잡힘")
    _TOTAL_PAT = [r"역방향 시험 \((\d+)가지\)", r"(\d+)가지로 일부러",
                  r"`\s*\((\d+)가지\)"]
    _CAUGHT_PAT = [r"(\d+)가지가 보고", r"(\d+)가지 탐지"]
    _seen = 0
    for _rel in ["README.md", "SPEC.md"]:
        _doc = (ROOT / _rel).read_text(encoding="utf-8")
        for _pats, _want, _what in ((_TOTAL_PAT, _n_all, "시험 수"),
                                    (_CAUGHT_PAT, _n_caught, "탐지 수")):
            for _p in _pats:
                for _hit in re.findall(_p, _doc):
                    _seen += 1
                    ok(int(_hit) == _want,
                       f"{_rel} 의 {_what} {_hit} != 실제 {_want}")
    # 한 자리도 못 찾았다면 문장이 바뀐 것이다. 그때는 이 검사가 아무것도 보지 않은
    # 셈이므로, 통과시키지 않고 멈춘다.
    ok(_seen >= 2, f"문서에서 역방향 시험 수를 적은 문장을 {_seen}군데밖에 찾지 못했다")

    if bad:
        print(f"어긋난 항목 {len(bad)}건 (검사 {checks}개)")
        for b in bad:
            print("  -", b)
        return 1
    print(f"검사 {checks}개 전부 일치 (작업 1·작업 2 결과 CSV 재집계, 세 README 대조)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
