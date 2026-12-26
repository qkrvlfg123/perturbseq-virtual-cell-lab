"""검증 도구의 역방향 시험. 기준의 "검증 도구 자체를 검증함" 항목에 해당합니다.

하는 일
    1. 검증에 쓰이는 파일(결과 표·요약 JSON·잠금 파일·실행 스냅샷)과 코드를 임시 폴더로 복사합니다
    2. 기준마다 값을 하나씩 일부러 어긋나게 바꿉니다
    3. 임시 폴더에서 `validate.py --only <ID>` 를 돌려 PASS 가 FAIL 로 바뀌는지 확인합니다

바뀌지 않는 항목은 그 기준이 아무것도 걸러내지 못한다는 뜻이므로 종료 코드 1로 끝납니다.
원본 results/ 는 바꾸지 않습니다. 원본 h5ad 는 읽기만 합니다(V01·V03 은 비교 쪽을 바꿔 시험합니다).

사용법:  .venv/Scripts/python.exe validate_selftest.py
필요한 것: 한 번 이상의 전체 실행 결과(results/pseudobulk_lfc.parquet 포함)
"""
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent

# 출력을 파이프·파일로 넘기면 Windows 가 콘솔 기본 인코딩(cp949)을 잡아 '—'·'−' 를
# 찍다가 UnicodeEncodeError 로 죽습니다. 판정이나 대조를 끝내기 전에 죽어도 종료 코드는
# 미달과 같은 숫자여서, 크래시가 판정으로 읽힙니다. 출력 인코딩을 utf-8 로 고정해 막습니다.
for _stream in (sys.stdout, sys.stderr):
    if hasattr(_stream, "reconfigure"):
        _stream.reconfigure(encoding="utf-8")
RES = ROOT / "results"
COPY_RESULT_FILES = [
    "data_audit.json", "response_genes.csv", "step1_cells_per_perturbation.csv",
    "step2_perturbation_meta.csv", "step2_summary.json", "step2_target_gene_check.csv",
    "step3_cluster_enrichment.csv", "step3_clusters.csv", "step3_summary.json",
    "step4_alpha_leave_one_pair_out.csv", "step4_genetic_interactions.csv",
    "step4_prediction_eval.csv", "step4_summary.json", "step5_summary.json",
    "pseudobulk_lfc.parquet",
]


# --- 기준을 깨뜨리는 방법 ---
def break_v01(tmp):
    """원본 파일 해시 기대값을 다른 값으로 바꿉니다(원본 700MB 를 건드리지 않고 비교 쪽을 시험)."""
    p = tmp / "validate.py"
    p.write_text(p.read_text(encoding="utf-8").replace(
        'SPEC_MD5 = "c870e6967d91c017d9da827bab183cd6"', 'SPEC_MD5 = "0" * 32'), encoding="utf-8")


def break_v02(tmp):
    lock = json.loads((tmp / "locks" / "data_lock.json").read_text(encoding="utf-8"))
    k = sorted(lock["genesets"])[0]
    lock["genesets"][k]["sha256"] = "0" * 64
    (tmp / "locks" / "data_lock.json").write_text(json.dumps(lock, ensure_ascii=False), encoding="utf-8")


def break_v03(tmp):
    """교란 이름을 표적으로 나누는 함수를 고장 냅니다 → nperts 와 어긋난 세포가 생겨야 합니다."""
    p = tmp / "scripts" / "common.py"
    src = p.read_text(encoding="utf-8")
    src = src.replace('    return [g for g in pert.split("_") if g and g != "ctrl"]',
                      '    return [pert]  # selftest: 일부러 고장 냄')
    p.write_text(src, encoding="utf-8")


def break_v04(tmp):
    lfc = pd.read_parquet(tmp / "results" / "pseudobulk_lfc.parquet")
    lfc.iloc[0, 0] = float("nan")
    lfc.to_parquet(tmp / "results" / "pseudobulk_lfc.parquet")


def break_v05(tmp):
    p = tmp / "results" / "data_audit.json"
    d = json.loads(p.read_text(encoding="utf-8"))
    d["bias"]["n_control_cells"] = 100
    p.write_text(json.dumps(d, ensure_ascii=False), encoding="utf-8")


def break_v06(tmp):
    p = tmp / "results" / "step2_perturbation_meta.csv"
    meta = pd.read_csv(p, index_col=0)
    meta.iloc[0, meta.columns.get_loc("n_cells")] = 5
    meta.to_csv(p)


def break_v07(tmp):
    p = tmp / "results" / "step2_target_gene_check.csv"
    tg = pd.read_csv(p)
    tg["lfc"] = -tg["lfc"].abs()  # 표적 유전자가 전부 내려간 것으로 바꿈
    tg.to_csv(p, index=False)


def break_v08(tmp):
    p = tmp / "results" / "step2_summary.json"
    d = json.loads(p.read_text(encoding="utf-8"))
    d["split_half_r_median_single"] = 0.05
    p.write_text(json.dumps(d, ensure_ascii=False), encoding="utf-8")


def break_v09(tmp):
    """반응 유전자 목록을 바꿔치기한다 → 단일 교란만으로 재현되지 않아야 합니다."""
    p = tmp / "results" / "response_genes.csv"
    g = pd.read_csv(p)
    g["gene"] = g["gene"].iloc[::-1].to_numpy()
    g.to_csv(p, index=False)


def break_v10(tmp):
    p = tmp / "results" / "step4_summary.json"
    d = json.loads(p.read_text(encoding="utf-8"))
    d["median_metrics"]["천장(다른 절반)"]["r_all"] = 0.1  # 천장이 기준선보다 낮아지면 평가 설계가 깨진 것
    p.write_text(json.dumps(d, ensure_ascii=False), encoding="utf-8")


def break_v11(tmp):
    runs = sorted((tmp / "results" / "runs").glob("run_*"), key=lambda q: int(q.name.split("_")[1]))
    p = runs[-1] / "step4_summary.json"
    d = json.loads(p.read_text(encoding="utf-8"))
    d["median_metrics"]["천장(다른 절반)"]["r_all"] += 0.01  # 마지막 실행 결과만 살짝 바꿈
    p.write_text(json.dumps(d, ensure_ascii=False), encoding="utf-8")


CASES = [
    ("V01", "원본 해시 기대값을 다른 값으로", break_v01),
    ("V02", "유전자 집합 잠금 해시를 다른 값으로", break_v02),
    ("V03", "교란 이름 분해 함수를 고장 냄", break_v03),
    ("V04", "LFC 표에 NaN 한 개 넣음", break_v04),
    ("V05", "대조군 세포를 100개로 줄임", break_v05),
    ("V06", "최소 세포 수를 5개로 줄임", break_v06),
    ("V07", "표적 유전자 LFC 를 전부 음수로", break_v07),
    ("V08", "split-half r 을 0.05로 낮춤", break_v08),
    ("V09", "반응 유전자 순서를 뒤집음", break_v09),
    ("V10", "천장 성능을 0.1로 낮춤", break_v10),
    ("V11", "마지막 실행 스냅샷의 값을 바꿈", break_v11),
]


def prepare(tmp):
    shutil.copy(ROOT / "validate.py", tmp / "validate.py")
    shutil.copytree(ROOT / "scripts", tmp / "scripts")
    shutil.copytree(ROOT / "locks", tmp / "locks")
    (tmp / "results").mkdir()
    for name in COPY_RESULT_FILES:
        shutil.copy(RES / name, tmp / "results" / name)
    shutil.copytree(RES / "runs", tmp / "results" / "runs")


# CI 가 돌리는 --only 목록. 여기서 고정해 두면 기준 ID 를 바꿀 때 이 시험이 먼저 깨집니다.
CI_ONLY = "V05,V06,V07,V08,V10,V11"


def run_args(tmp, args):
    """인자를 그대로 넘겨 돌리고 종료 코드를 돌려줍니다."""
    r = subprocess.run([sys.executable, str(tmp / "validate.py"), *args], cwd=str(tmp),
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    return r.returncode, r.stdout + r.stderr


def coverage_cases(base, works):
    """"검사를 안 돌렸는데 통과" 가 되는지 시험합니다.

    기준별 판정이 뒤집히는지(위 CASES)와 별개의 문제입니다. 2026-12-07 까지
    validate.py --only V99 는 검사 0개로 종료 코드 0 이었습니다. CI 가 --only 로 돌리므로,
    기준 ID 를 바꾸거나 오타를 내면 검사가 줄어든 채 초록으로 남았습니다.

    대조(E00·E03)를 함께 둡니다. 바꾸지 않은 상태가 0 으로 끝나는 것까지 봐야
    "잡아냅니다" 가 성립합니다.
    """
    cases = [
        ("E00 대조 - 있는 ID 하나", ["--only", "V05"], 0),
        ("E01 없는 ID", ["--only", "V99"], 2),
        ("E02 오타가 섞인 목록", ["--only", "V05,V0X"], 2),
        (f"E03 대조 - CI 목록({CI_ONLY})", ["--only", CI_ONLY], 0),
    ]
    rows = []
    for name, args, want in cases:
        work = Path(tempfile.mkdtemp(prefix="psv_selftest_cov_"))
        works.append(work)
        shutil.copytree(base, work, dirs_exist_ok=True)
        got, out = run_args(work, args)
        rows.append((name, want, got, got == want, out))
    return rows

def run_only(tmp, cid):
    r = subprocess.run([sys.executable, str(tmp / "validate.py"), "--only", cid],
                       cwd=str(tmp), capture_output=True, text=True, encoding="utf-8", errors="replace")
    m = re.search(r"^" + cid + r"\s+(PASS|FAIL)", r.stdout, re.M)
    return (m.group(1) if m else "결과 없음"), r.stdout + r.stderr


def main():
    missing = [n for n in COPY_RESULT_FILES if not (RES / n).exists()]
    if missing:
        print("먼저 run_all.py 로 전체 실행이 필요합니다. 없는 파일:", missing)
        return 1
    base = Path(tempfile.mkdtemp(prefix="psv_selftest_base_"))
    works = []
    try:
        prepare(base)
        rows = []
        for cid, desc, breaker in CASES:
            work = Path(tempfile.mkdtemp(prefix="psv_selftest_"))
            works.append(work)
            shutil.copytree(base, work, dirs_exist_ok=True)
            before, out = run_only(work, cid)
            breaker(work)
            after, out2 = run_only(work, cid)
            rows.append((cid, desc, before, after, before == "PASS" and after == "FAIL", out2))

        width = max(len(d) for _, d, *_ in rows)
        print("검증 도구 역방향 시험 — 값을 일부러 어긋나게 바꿨을 때의 판정\n")
        print(f"{'ID':4s} {'바꾼 내용':{width}s} {'원래':5s} {'바꾼 뒤':6s} 결과")
        for cid, desc, before, after, ok, out2 in rows:
            print(f"{cid:4s} {desc:{width}s} {before:5s} {after:6s} {'OK' if ok else '덮이지 않음'}")
        cov = coverage_cases(base, works)
        print("")
        print("검사 범위와 종료 코드(기준별 판정과 별개)")
        for name, want, got, ok, _ in cov:
            print(f"  {name:38s} 기대 {want}  관측 {got}  {'OK' if ok else '어긋남'}")

        bad = [r for r in rows if not r[4]]
        bad_cov = [c for c in cov if not c[3]]
        print(f"\n{len(rows)}개 중 {len(rows) - len(bad)}개가 기대대로 바뀜. 덮이지 않은 기준 {len(bad)}개.")
        for cid, desc, before, after, ok, out2 in bad:
            print(f"\n--- {cid} 출력 ---\n{out2[:1500]}")
        for name, want, got, ok, out in bad_cov:
            print(f"\n--- {name} 출력 ---\n{out[:1000]}")
        return 1 if (bad or bad_cov) else 0
    finally:
        shutil.rmtree(base, ignore_errors=True)
        for w in works:
            shutil.rmtree(w, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
