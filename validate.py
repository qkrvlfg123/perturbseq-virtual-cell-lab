"""SPEC.md 5절 검증 기준(V01~V11)을 확인하고 results/validation_report.md에 PASS/FAIL을 씁니다.

기준값은 SPEC에서 실행 전에 정한 값을 그대로 씁니다. 실패하면 FAIL로 남기고 이유는 DECISIONS.md에 적습니다.
하나라도 FAIL이면 종료 코드 1을 돌려줍니다.

`--only V05,V07` 를 붙이면 그 기준만 판정하고 리포트 파일은 쓰지 않습니다(validate_selftest.py 가 씁니다).
"""
import hashlib
import json
import math
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent

# 출력을 파이프·파일로 넘기면 Windows 가 콘솔 기본 인코딩(cp949)을 잡아 '—'·'−' 를
# 찍다가 UnicodeEncodeError 로 죽습니다. 판정이나 대조를 끝내기 전에 죽어도 종료 코드는
# 미달과 같은 숫자여서, 크래시가 판정으로 읽힙니다. 출력 인코딩을 utf-8 로 고정해 막습니다.
for _stream in (sys.stdout, sys.stderr):
    if hasattr(_stream, "reconfigure"):
        _stream.reconfigure(encoding="utf-8")
RES = ROOT / "results"
sys.path.insert(0, str(ROOT / "scripts"))
from common import DATA, split_targets  # noqa: E402

SPEC_MD5 = "c870e6967d91c017d9da827bab183cd6"
SPEC_SHA = "efde6f5301fe256725dce1d980f37bd96a13481a9a16135515897368e631affc"
results = []
# 일부만 판정할 때는 기존 리포트를 덮지 않습니다
ONLY = sys.argv[sys.argv.index("--only") + 1].split(",") if "--only" in sys.argv else None
ALL_IDS = []  # 아래에서 채웁니다. --only 로 받은 ID 가 실제로 있는지 확인하는 데 씁니다


def check(cid, name, fn):
    if ONLY and cid not in ONLY:
        return
    try:
        ok, detail = fn()
    except Exception as e:  # 검사 자체가 깨지면 FAIL로 기록합니다
        ok, detail = False, f"검사 오류: {e!r}"
    results.append((cid, name, "PASS" if ok else "FAIL", detail))


def file_hash(path, algo):
    h = hashlib.new(algo)
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load(name):
    return json.load(open(RES / name, encoding="utf-8"))


def v01():
    p = DATA / "norman2019.h5ad"
    md5, sha = file_hash(p, "md5"), file_hash(p, "sha256")
    return md5 == SPEC_MD5 and sha == SPEC_SHA, f"md5={md5[:12]}…, sha256={sha[:12]}…"


def v02():
    lock = json.load(open(ROOT / "locks" / "data_lock.json", encoding="utf-8"))
    bad = [k for k, v in lock["genesets"].items() if file_hash(DATA / "genesets" / v["file"], "sha256") != v["sha256"]]
    return not bad and len(lock["genesets"]) == 5, f"잠금 {len(lock['genesets'])}개, 불일치 {bad}"


def v03():
    import anndata as ad
    obs = ad.read_h5ad(DATA / "norman2019_lognorm.h5ad", backed="r").obs
    na = int(obs["perturbation"].isna().sum())
    mism = int(sum(len(split_targets(p)) != int(n) for p, n in zip(obs["perturbation"].astype(str), obs["nperts"])))
    return na == 0 and mism == 0, f"라벨 결측 {na}, nperts 불일치 {mism}"


def v04():
    lfc = pd.read_parquet(RES / "pseudobulk_lfc.parquet")
    n = int(lfc.isna().sum().sum())
    return n == 0, f"NaN {n}개 / 값 {lfc.size:,}개"


def v05():
    n = load("data_audit.json")["bias"]["n_control_cells"]
    return n >= 5000, f"대조군 세포 {n:,}개 (기준 ≥ 5,000)"


def v06():
    meta = pd.read_csv(RES / "step2_perturbation_meta.csv", index_col=0)
    return int(meta.n_cells.min()) >= 30, f"최소 {int(meta.n_cells.min())}개 (기준 ≥ 30)"


def v07():
    tg = pd.read_csv(RES / "step2_target_gene_check.csv")
    meta = pd.read_csv(RES / "step2_perturbation_meta.csv", index_col=0)
    s = tg[tg.perturbation.isin(meta.index[meta.kind == "single"])].dropna(subset=["lfc"])
    frac = float((s.lfc > 0).mean())
    return frac >= 0.8, f"LFC>0 비율 {frac:.3f} ({int((s.lfc > 0).sum())}/{len(s)}, 기준 ≥ 0.80)"


def v08():
    r = load("step2_summary.json")["split_half_r_median_single"]
    return r >= 0.3, f"단일 split-half r 중앙값 {r:.3f} (기준 ≥ 0.30)"


def v09():
    lfc = pd.read_parquet(RES / "pseudobulk_lfc.parquet").loc["full"]
    meta = pd.read_csv(RES / "step2_perturbation_meta.csv", index_col=0)
    singles = meta.index[meta.kind == "single"].tolist()
    resp_saved = pd.read_csv(RES / "response_genes.csv")["gene"].tolist()
    resp_re = lfc.loc[singles].var(axis=0).sort_values(ascending=False).index[:1000].tolist()
    same_resp = resp_saved == resp_re
    # α를 '그 쌍을 뺀 나머지'로 독립 재계산합니다(반복문으로 직접 더하는 다른 구현)
    alpha = pd.read_csv(RES / "step4_alpha_leave_one_pair_out.csv", index_col=0)["alpha"]
    pairs = alpha.index.tolist()
    vec = {d: (lfc.loc[d, resp_saved].to_numpy(),
               lfc.loc[split_targets(d)[0], resp_saved].to_numpy() + lfc.loc[split_targets(d)[1], resp_saved].to_numpy()) for d in pairs}
    worst = 0.0
    for d in pairs:
        num = sum(float(y @ s) for e, (y, s) in vec.items() if e != d)
        den = sum(float(s @ s) for e, (y, s) in vec.items() if e != d)
        worst = max(worst, abs(num / den - alpha[d]))
    return same_resp and worst < 1e-12, f"반응 유전자 단일만으로 재현 {same_resp}, α 최대 차이 {worst:.2e} ({len(pairs)}쌍)"


def v10():
    m = load("step4_summary.json")["median_metrics"]
    ceil = m["천장(다른 절반)"]["r_all"]
    others = {k: v["r_all"] for k, v in m.items() if k != "천장(다른 절반)" and v["r_all"] is not None and not math.isnan(v["r_all"])}
    return all(ceil > v for v in others.values()), f"천장 {ceil:.3f} vs " + ", ".join(f"{k} {v:.3f}" for k, v in others.items())


def flatten(x, prefix=""):
    if isinstance(x, dict):
        for k, v in x.items():
            yield from flatten(v, f"{prefix}/{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from flatten(v, f"{prefix}[{i}]")
    else:
        yield prefix, x


def v11():
    runs = sorted((RES / "runs").glob("run_*"), key=lambda p: int(p.name.split("_")[1]))
    if len(runs) < 2:
        return False, "실행 스냅샷이 2개 미만(python run_all.py --twice 필요)"
    a, b = runs[-2], runs[-1]
    n_num, worst, diffs = 0, 0.0, []
    for f in sorted(a.glob("*.json")):
        fa, fb = dict(flatten(json.load(open(f, encoding="utf-8")))), dict(flatten(json.load(open(b / f.name, encoding="utf-8"))))
        if fa.keys() != fb.keys():
            diffs.append(f"{f.name}: 키 다름")
            continue
        for k in fa:
            x, y = fa[k], fb[k]
            if isinstance(x, (int, float)) and not isinstance(x, bool):
                n_num += 1
                if not (isinstance(x, float) and math.isnan(x)):
                    rel = abs(x - y) / max(abs(x), 1e-12)
                    worst = max(worst, rel)
            elif x != y:
                diffs.append(f"{f.name}{k}")
    for f in sorted(a.glob("*.csv")):
        ta, tb = pd.read_csv(f), pd.read_csv(b / f.name)
        num = ta.select_dtypes("number").columns
        if not ta.drop(columns=num).equals(tb.drop(columns=num)):
            diffs.append(f"{f.name}: 문자열 열 다름")
        if len(num):
            d = np.nanmax(np.abs(ta[num].to_numpy() - tb[num].to_numpy()) / np.maximum(np.abs(ta[num].to_numpy()), 1e-12))
            worst = max(worst, float(d))
    ok = worst < 1e-6 and not diffs
    return ok, f"{a.name} vs {b.name}: 숫자 {n_num}개 최대 상대오차 {worst:.2e}, 숫자 아닌 값 차이 {len(diffs)}건 {diffs[:5]}"


for cid, name, fn in [("V01", "원본 파일 무결성", v01), ("V02", "유전자 집합 무결성", v02), ("V03", "라벨 결측", v03),
                      ("V04", "LFC 결측", v04), ("V05", "대조군 크기", v05), ("V06", "최소 세포 수", v06),
                      ("V07", "CRISPRa 작동", v07), ("V08", "서명 재현성", v08), ("V09", "누수 규칙", v09),
                      ("V10", "평가 설계 타당성", v10), ("V11", "재실행 일치", v11)]:
    check(cid, name, fn)
    ALL_IDS.append(cid)

# --only 로 받은 ID 가 하나도 안 돌았거나 그런 ID 가 없으면 조용히 통과하게 됩니다.
# 고치기 전에는 validate.py --only V99 가 검사 0개로 종료 코드 0 이었습니다. CI 가 --only 로
# 돌리므로, ID 를 바꾸거나 오타를 내면 검사가 줄어든 채 초록으로 남습니다.
if ONLY is not None:
    unknown = [c for c in ONLY if c not in ALL_IDS]
    if unknown:
        print(f"--only 에 없는 기준 ID: {unknown} (있는 것: {ALL_IDS})")
        sys.exit(2)
if not results:
    print("돌린 검사가 0개입니다. 검사하지 않은 것을 통과로 적지 않습니다.")
    sys.exit(2)

lines = [f"# 검증 보고서", "", f"실행 시각: {datetime.now():%Y-%m-%d %H:%M}", "", "기준은 `SPEC.md` 5절에 실행 전에 정한 값.", "",
         "| ID | 항목 | 결과 | 세부 |", "|---|---|---|---|"]
lines += [f"| {c} | {n} | **{s}** | {d} |" for c, n, s, d in results]
n_fail = sum(s == "FAIL" for *_, s, _ in results)
lines += ["", f"PASS {len(results) - n_fail}개, FAIL {n_fail}개."]
if ONLY is None:
    (RES / "validation_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
for c, n, s, d in results:
    print(f"{c} {s:4s} {n}: {d}")
sys.exit(1 if n_fail else 0)
