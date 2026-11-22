"""5단계: 유전자 교란 서명을 약물 서명(LINCS L1000)과 비교해 '같은 변화를 일으키는 약'과 '반대로 되돌리는 약'을 찾음.

- 질의(query): 3단계 군집 평균 서명, 그리고 대표 단일 교란 몇 개의 상위 증가 100개·감소 100개 유전자
- 약물 쪽: Enrichr의 LINCS_L1000_Chem_Pert_Consensus_Sigs(약물마다 여러 세포주를 합친 증가/감소 유전자 목록)
- 점수(집합 겹침 기반 연결성 점수):
    CS = [(질의↑∩약↑) + (질의↓∩약↓) − (질의↑∩약↓) − (질의↓∩약↑)] / (질의 유전자 수)
  양수면 비슷한 변화(모방), 음수면 반대 변화(역전)임
- 무작위 유전자 집합 1000개로 만든 귀무분포로 z 점수를 냄
- 민감도 분석: 백혈병 세포주(L1000 안의 골수계 세포주)만의 서명으로 다시 계산해 순위 유지 여부를 봄
"""
from common import DATA, PSEUDO, RES, SEED, plt, savefig  # noqa: I001

import json
import re
from collections import defaultdict

import numpy as np
import pandas as pd


rng = np.random.default_rng(SEED)
lfc = pd.read_parquet(PSEUDO).loc["full"]
clusters = pd.read_csv(RES / "step3_clusters.csv", index_col=0)["cluster"]
s3 = json.load(open(RES / "step3_summary.json", encoding="utf-8"))

cons = json.load(open(DATA / "genesets" / "LINCS_L1000_Chem_Pert_Consensus_Sigs.json", encoding="utf-8"))
drugs = defaultdict(dict)
for k, genes in cons.items():
    m = re.match(r"(.+) (Up|Down)$", k)
    if m:
        drugs[m.group(1)][m.group(2)] = set(genes)
drugs = {d: v for d, v in drugs.items() if "Up" in v and "Down" in v}

universe = sorted(set(lfc.columns) & set().union(*[v["Up"] | v["Down"] for v in drugs.values()]))
gidx = {g: i for i, g in enumerate(universe)}
print(f"약물 {len(drugs):,}종, 공통 유전자 {len(universe):,}개")


def to_mat(sets):
    M = np.zeros((len(sets), len(universe)), dtype=np.float32)
    for i, s in enumerate(sets):
        M[i, [gidx[g] for g in s if g in gidx]] = 1
    return M


names = sorted(drugs)
DU = to_mat([drugs[d]["Up"] for d in names])
DD = to_mat([drugs[d]["Down"] for d in names])
N_Q = 100


def cs(qu, qd):
    """qu, qd: (n_query, n_genes) 0/1. 반환: (n_query, n_drugs)."""
    return ((qu @ DU.T + qd @ DD.T) - (qu @ DD.T + qd @ DU.T)) / (qu.sum(1, keepdims=True) + qd.sum(1, keepdims=True))


def query_sets(sig: pd.Series):
    s = sig.reindex(universe)
    up = s.sort_values(ascending=False).index[:N_Q]
    dn = s.sort_values().index[:N_Q]
    return to_mat([set(up)]), to_mat([set(dn)])


# 귀무분포: 무작위 100+100 유전자
NULL = 1000
nu = np.zeros((NULL, len(universe)), dtype=np.float32)
nd = np.zeros((NULL, len(universe)), dtype=np.float32)
for i in range(NULL):
    pick = rng.choice(len(universe), 2 * N_Q, replace=False)
    nu[i, pick[:N_Q]] = 1
    nd[i, pick[N_Q:]] = 1
null = cs(nu, nd)
mu, sd = null.mean(0), null.std(0) + 1e-9

# 질의는 두 가지로 만듦: [원] = 대조군 대비 LFC 그대로, [고유] = 공통 반응(단일 교란 평균)을 뺀 서명
# 공통 반응은 거의 모든 교란에 들어 있어서 [원]으로만 하면 어떤 질의든 같은 약이 위로 올라오기 쉬움(D08)
single_names = [p for p in lfc.index if "_" not in p]
common_sig = lfc.loc[single_names].mean()
base = {}
for k, info in s3["clusters"].items():
    if len(info["members"]) >= 2:
        base[f"군집{k}(" + ",".join(info["members"][:3]) + ")"] = lfc.loc[info["members"]].mean()
for p in ["KLF1", "CEBPA", "CEBPE", "SPI1", "CDKN1A"]:
    if p in lfc.index:
        base[p] = lfc.loc[p]
queries = {}
for qn, sig in base.items():
    queries[f"{qn} [원]"] = sig
    queries[f"{qn} [고유]"] = sig - common_sig

out = {}
rows = []
for qn, sig in queries.items():
    qu, qd = query_sets(sig)
    score = cs(qu, qd)[0]
    z = (score - mu) / sd
    df = pd.DataFrame({"drug": names, "cs": score, "z": z}).sort_values("z")
    out[qn] = {"mimic_top10": df.tail(10)[::-1][["drug", "cs", "z"]].round(3).values.tolist(),
               "reverse_top10": df.head(10)[["drug", "cs", "z"]].round(3).values.tolist()}
    for _, r in df.iterrows():
        rows.append({"query": qn, **r.to_dict()})
res = pd.DataFrame(rows)
res.to_csv(RES / "step5_connectivity_consensus.csv.gz", index=False)

# 레티노산 계열 확인용: 과립구 분화를 일으키는 대표 약(ATRA)의 쿼리별 순위
ra = [d for d in names if re.search(r"tretinoin|retinoic|am-580|tamibarotene|bexarotene", d, re.I)]
ra_rank = {}
for qn in queries:
    sub = res[res["query"] == qn].sort_values("z", ascending=False).reset_index(drop=True)
    ra_rank[qn] = {d: int(sub.index[sub.drug == d][0]) + 1 for d in ra}

# 민감도 분석: 골수계 백혈병 세포주 서명만
MYELOID = {"U937", "THP1", "PL21", "SKM1", "HL60", "NOMO1", "MOLM13", "MOLM14", "OCIAML2", "OCIAML3", "KASUMI1", "MV411", "NB4"}
up_lib = json.load(open(DATA / "genesets" / "LINCS_L1000_Chem_Pert_up.json", encoding="utf-8"))
dn_lib = json.load(open(DATA / "genesets" / "LINCS_L1000_Chem_Pert_down.json", encoding="utf-8"))
keys = [k for k in up_lib if k in dn_lib and len(k.split(" ")) > 1 and k.split(" ")[1].split("-")[0] in MYELOID]
print(f"골수계 세포주 서명 {len(keys)}개")
sens = {}
if keys:
    KU, KD = to_mat([set(up_lib[k]) for k in keys]), to_mat([set(dn_lib[k]) for k in keys])
    drug_of = [k.split("-", 1)[1].rsplit("-", 1)[0].lower() if "-" in k else k for k in keys]
    for qn, sig in queries.items():
        qu, qd = query_sets(sig)
        sc_ = (((qu @ KU.T + qd @ KD.T) - (qu @ KD.T + qd @ KU.T)) / (2 * N_Q))[0]
        df = pd.DataFrame({"sig": keys, "drug": drug_of, "cs": sc_}).groupby("drug")["cs"].max().sort_values(ascending=False)
        sens[qn] = {"mimic_top10": df.head(10).round(3).to_dict(), "reverse_top5": df.tail(5).round(3).to_dict()}
    # 합의 서명 상위 50 모방 약물과 골수계 상위 50의 겹침
    for qn in queries:
        a = {d.lower() for d, *_ in out[qn]["mimic_top10"]}
        sens[qn]["overlap_consensus_top10_in_myeloid_drugs"] = sorted(a & set(drug_of))

# 특이성: 질의들의 상위 10 모방 약물이 얼마나 서로 겹치는지. 서로 다른 약이 많을수록 질의마다 다른 답을 줌
spec = {}
for v in ["[원]", "[고유]"]:
    tops = [d for qn in queries if qn.endswith(v) for d, *_ in out[qn]["mimic_top10"]]
    spec[v] = {"n_queries": sum(qn.endswith(v) for qn in queries), "n_top10_slots": len(tops), "n_distinct_drugs": len(set(tops)),
               "most_common": pd.Series(tops).value_counts().head(5).to_dict()}

summary = {"specificity": spec, "n_drugs": len(drugs), "n_universe_genes": len(universe), "n_myeloid_signatures": len(keys),
           "queries": list(queries), "results": out, "retinoid_ranks(1=가장 모방)": ra_rank, "myeloid_sensitivity": sens}
json.dump(summary, open(RES / "step5_summary.json", "w", encoding="utf-8"), ensure_ascii=False, indent=2, default=float)
for qn in queries:
    print(qn)
    print("   모방:", [f"{d}({z:.1f})" for d, c, z in out[qn]["mimic_top10"][:6]])
    print("   역전:", [f"{d}({z:.1f})" for d, c, z in out[qn]["reverse_top10"][:6]])
print("레티노이드 순위:", ra_rank)

# 그림: 대표 단일 교란 [고유] 질의별 상위 모방/역전 약물 z 점수
qs = [q for q in queries if q.endswith("[고유]") and not q.startswith("군집")]
fig, axes = plt.subplots(len(qs), 1, figsize=(10, 2.3 * len(qs)))
axes = np.atleast_1d(axes)
for ax, qn in zip(axes, qs):
    top = out[qn]["mimic_top10"][:8][::-1]
    bot = out[qn]["reverse_top10"][:8]
    labs = [d for d, *_ in bot] + [d for d, *_ in top]
    vals = [z for *_, z in bot] + [z for *_, z in top]
    ax.barh(range(len(vals)), vals, color=["#c44"] * len(bot) + ["#3a6ea5"] * len(top))
    ax.set_yticks(range(len(vals))); ax.set_yticklabels(labs, fontsize=6)
    ax.axvline(0, color="k", lw=0.5)
    ax.set_title(f"{qn}: 파랑=같은 변화(모방), 빨강=반대 변화(역전)", fontsize=9)
axes[-1].set_xlabel("연결성 z 점수 (무작위 유전자 집합 대비)")
savefig(fig, "step5_drug_connectivity.png")
