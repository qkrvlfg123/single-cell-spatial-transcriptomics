"""재실행 일치 확인 - 같은 입력으로 두 번 돌려 같은 결과 표가 나오는지 본다.

실행
    python repro_check.py                      # 데이터 없이 되는 범위만 (표준 라이브러리)
    .venv\\Scripts\\python.exe repro_check.py --full               # 분석 단계를 두 번
    .venv\\Scripts\\python.exe repro_check.py --full --write-report

왜 두 번 돌리는지
    seed 를 박는 것이 목적이 아니라 "같은 입력에 같은 결과"가 목적이다. Leiden 군집화,
    UMAP, 이웃 탐색은 난수와 스레드 수에 모두 영향을 받고, 사전 순회 순서나 경로가 결과에
    섞이면 재실행에서 군집 번호와 유전자 순서가 흔들린다. 그래서 두 번째 실행은 조건을
    하나 바꾼다 - PYTHONHASHSEED 를 다른 값으로 두고, 코드와 데이터를 복사한 임시 폴더
    경로도 다르게 한다.

비교 범위 (--full)
    작업 1  step1 QC·정규화·HVG → step2 PCA·군집·UMAP → step3 세포타입 annotation
    작업 2  step1 로드·QC → step2 공간 도메인 → step3 공간 변이 유전자 → step4 deconvolution
    두 실행의 results/*.csv 를 바이트로 비교하고, 저장소에 커밋된 CSV 와도 대조한다.

덮지 못하는 범위
    작업 1 의 step4(차등발현·경로분석)는 gseapy 가 Enrichr 서버를 호출한다. 서버의 유전자
    집합 버전이 바뀌면 결과가 달라지므로 재실행 비교에 넣지 않는다. 커밋된 enrich/gsea CSV 와
    문서 수치의 대조는 check_numbers.py 가 담당한다.
    그림(PNG)은 생성 시각이 바이트에 섞여 재실행마다 달라지므로 비교하지 않는다.
    h5ad 중간 파일도 비교하지 않는다 - 압축 메타데이터가 실행마다 달라질 수 있어, 문서가
    인용하는 결과 CSV 를 비교 대상으로 둔다.
"""
import argparse
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

ROOT = Path(__file__).resolve().parent

# (작업 폴더, 스크립트, 그 단계가 입력으로 쓰는 data/ 파일)
STEPS = [
    ("01_scrna_pbmc3k", "step1_qc_norm_hvg.py", ["pbmc3k_raw.h5ad"]),
    ("01_scrna_pbmc3k", "step2_pca_cluster_umap.py", []),
    ("01_scrna_pbmc3k", "step3_annotation.py", []),
    ("02_spatial_visium", "step1_load_qc.py", ["visium"]),
    ("02_spatial_visium", "step2_spatial_domains.py", []),
    ("02_spatial_visium", "step3_spatially_variable_genes.py", []),
    ("02_spatial_visium", "step4_deconvolution.py", ["sc_mouse_cortex.h5ad"]),
]


def run(args, cwd, hashseed):
    env = dict(os.environ)
    env["PYTHONHASHSEED"] = str(hashseed)
    env["PYTHONIOENCODING"] = "utf-8"
    env["MPLBACKEND"] = "Agg"
    # 스레드 수를 고정한다. 병렬 축약 순서가 바뀌면 부동소수점 합이 달라질 수 있다.
    for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
              "NUMEXPR_NUM_THREADS"):
        env[k] = "1"
    p = subprocess.run([sys.executable, *[str(a) for a in args]], cwd=str(cwd), env=env,
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    return p.returncode, p.stdout, p.stderr


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def csv_map(base):
    out = {}
    for folder in ("01_scrna_pbmc3k", "02_spatial_visium"):
        d = Path(base) / folder / "results"
        if d.is_dir():
            for p in sorted(d.glob("*.csv")):
                out[f"{folder}/{p.name}"] = sha(p)
    return out


def without_data(bad, report):
    outs = []
    for hashseed in ("0", "12345"):
        d = Path(tempfile.mkdtemp(prefix="repro_nodata_"))
        try:
            rc, so, se = run([ROOT / "check_numbers.py"], d, hashseed)
            outs.append((rc, so.strip()))
        finally:
            shutil.rmtree(d, ignore_errors=True)
    if outs[0] != outs[1]:
        bad.append("check_numbers.py 의 판정이나 출력이 조건에 따라 달라짐")
    elif outs[0][0] != 0:
        # 두 실행이 서로 같아도 검사 자체가 실패(0 아님)했다면 통과로 적으면 안 된다.
        bad.append(f"check_numbers.py 가 두 조건에서 똑같이 실패함(종료 코드 {outs[0][0]}) "
                   "- 문서 수치와 커밋된 결과가 어긋난 상태다")
    else:
        report.append("check_numbers.py 를 두 조건(PYTHONHASHSEED 0/12345, 서로 다른 작업 폴더)"
                      "으로 돌려 종료 코드 0 와 출력 일치")


def stage(dst, needed):
    (dst / "data").mkdir(parents=True, exist_ok=True)
    for folder in ("01_scrna_pbmc3k", "02_spatial_visium"):
        (dst / folder / "results").mkdir(parents=True, exist_ok=True)
        (dst / folder / "figures").mkdir(parents=True, exist_ok=True)
        for _, script, _ in STEPS:
            src = ROOT / folder / script
            if src.is_file():
                shutil.copy2(src, dst / folder / script)
    for name in needed:
        src = ROOT / "data" / name
        if not src.exists():
            return f"입력 데이터를 찾지 못함: {src}"
        if src.is_dir():
            shutil.copytree(src, dst / "data" / name, dirs_exist_ok=True)
        else:
            shutil.copy2(src, dst / "data" / name)
    return None


def full(bad, report):
    needed = [n for _, _, names in STEPS for n in names]
    tmp = Path(tempfile.mkdtemp(prefix="repro_"))
    runs = {}
    try:
        for name, hashseed in (("A", "0"), ("B", "12345")):
            d = tmp / f"run{name}_{hashseed}"
            err = stage(d, needed)
            if err:
                bad.append(err)
                return
            for folder, script, _ in STEPS:
                rc, so, se = run([d / folder / script], d, hashseed)
                if rc != 0:
                    bad.append(f"run{name} {folder}/{script} 실패(코드 {rc})\n{se[-1500:]}")
                    return
                print(f"    {folder}/{script} 완료")
            runs[name] = csv_map(d)
            print(f"  run{name} 완료 (PYTHONHASHSEED={hashseed}, CSV {len(runs[name])}개)")

        a, b = runs["A"], runs["B"]
        off = [k for k in sorted(set(a) | set(b)) if a.get(k) != b.get(k)]
        if off:
            bad.append(f"두 실행의 결과 CSV 가 다름: {len(off)}개 {off[:8]}")
        else:
            report.append(f"분석 7단계 2회 실행 - 결과 CSV {len(a)}개가 바이트 단위로 일치")

        want = csv_map(ROOT)
        shared = sorted(set(want) & set(a))
        diff = [k for k in shared if want[k] != a[k]]
        if diff:
            bad.append(f"커밋된 결과 CSV 와 {len(diff)}/{len(shared)}개가 다름: {diff}"
                       " - 커밋된 결과가 지금 코드의 산출물과 어긋난다")
        else:
            report.append(f"커밋된 결과 CSV {len(shared)}개와 바이트 단위로 일치")
        only = sorted(set(want) - set(a))
        if only:
            report.append(f"커밋본에만 있는 CSV {len(only)}개는 비교 범위 밖(Enrichr 호출 단계): "
                          f"{only}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true", help="분석 단계를 두 번 실행해 비교")
    ap.add_argument("--write-report", action="store_true")
    args = ap.parse_args()

    bad, report = [], []
    print("=== 재실행 일치 확인 ===")
    v = {"python": sys.version.split()[0]}
    if args.full:
        from importlib.metadata import version as _v
        for mod in ("scanpy", "squidpy", "anndata", "numpy", "pandas", "scikit-learn"):
            try:
                v[mod] = _v(mod)
            except Exception:
                v[mod] = "(없음)"
    print("환경: " + " · ".join(f"{k} {x}" for k, x in v.items()))

    print("\n[데이터 없이 되는 범위]")
    without_data(bad, report)

    if args.full:
        print("\n[분석 7단계를 두 번]")
        full(bad, report)
    else:
        report.append("--full 을 주지 않아 분석 단계 재실행은 건너뜀")

    print("\n=== 결과 ===")
    for line in report:
        print("  " + line)
    if bad:
        print("\n=== 어긋난 항목 ===")
        for line in bad:
            print("  " + line)
        print(f"\n재실행 일치 실패 - {len(bad)}건")
    else:
        print("\n재실행 일치 확인됨")

    if args.write_report and args.full:
        from datetime import date
        out = ROOT / "repro_report.md"
        lines = [
            "# 재실행 일치 확인 결과", "",
            f"확인 날짜 {date.today().isoformat()}. 생성 도구 `repro_check.py`.", "",
            "같은 입력으로 두 번 실행해 결과 CSV 를 바이트 단위로 비교한 기록. 두 번째 실행은 "
            "조건을 하나 바꿈 - `PYTHONHASHSEED` 를 다른 값으로 두고, 코드와 데이터를 복사한 "
            "임시 폴더 경로도 다르게 둠. 스레드 수는 1 로 고정(병렬 축약 순서가 바뀌면 부동소수점 "
            "합이 달라질 수 있음).", "",
            "## 환경", "", "| 항목 | 값 |", "| --- | --- |",
            *[f"| {k} | {x} |" for k, x in v.items()], "",
            "## 비교 결과", "", *[f"- {line}" for line in report], "",
        ]
        if bad:
            lines += ["## 어긋난 항목", "", *[f"- {line}" for line in bad], ""]
        lines += [
            "## 덮지 못한 범위", "",
            "- 작업 1 의 `step4_de_pathway.py` 는 gseapy 가 Enrichr 서버를 호출함. 서버의 유전자 "
            "집합 버전이 바뀌면 결과가 달라지므로 재실행 비교에 넣지 않음. 커밋된 enrich/gsea CSV "
            "와 문서 수치의 대조는 `check_numbers.py` 가 담당.",
            "- 원본 데이터 다운로드(scanpy·squidpy 내장 로더)는 외부에서 받는 단계라 비교 "
            "대상이 아님.",
            "- 그림(PNG)은 생성 시각이 바이트에 섞여 재실행마다 달라지므로 비교하지 않음.",
            "- h5ad 중간 파일은 압축 메타데이터가 실행마다 달라질 수 있어 비교하지 않음. 문서가 "
            "인용하는 결과 CSV 를 비교 대상으로 둠.",
            "", ]
        out.write_text("\n".join(lines), encoding="utf-8")
        print(f"\n기록: {out}")

    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
