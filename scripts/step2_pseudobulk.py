"""2단계: CRISPRa의 표적 유전자 활성화 여부를 확인하고, 교란별 발현 변화(서명)를 만듦.

- pseudo-bulk: 같은 교란을 받은 세포들의 log 발현 평균을 냄
- LFC(서명): 교란 평균 - 대조군 평균 (log1p 공간 차이라서 자연로그 배수변화에 가까움)
- 반으로 나눈 세포로 LFC를 두 번 계산해 재현성(split-half 상관)을 봄. 4단계 예측의 '천장'으로 씀
- t-검정으로 교란마다 유의하게 변한 유전자 수를 셈
"""
from common import PROC_H5AD, PSEUDO, RES, SEED, dump_json, plt, savefig, split_targets  # noqa: I001

import json

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

rng = np.random.default_rng(SEED)
adata = sc.read_h5ad(PROC_H5AD)
X = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
genes = adata.var_names.to_numpy()
pert = adata.obs["perturbation"].astype(str).to_numpy()
perts = sorted(set(pert) - {"control"})
print(f"세포 {adata.n_obs:,}개, 유전자 {adata.n_vars:,}개, 교란 {len(perts)}종")


def group_means(labels: np.ndarray, groups: list[str]) -> np.ndarray:
    """희소 지시행렬 곱으로 그룹별 평균을 한 번에 구함(세포 11만 개를 반복문 없이 처리)."""
    code = {g: i for i, g in enumerate(groups)}
    rows = np.array([code.get(l, -1) for l in labels])
    m = rows >= 0
    ind = sp.csr_matrix((np.ones(m.sum()), (rows[m], np.where(m)[0])), shape=(len(groups), len(labels)))
    n = np.asarray(ind.sum(1)).ravel()
    return np.asarray((ind @ X).todense()) / n[:, None], n


groups = ["control"] + perts
means, ncell = group_means(pert, groups)
ctrl = means[0]
lfc = pd.DataFrame(means[1:] - ctrl, index=perts, columns=genes)

# split-half: 교란마다 세포를 무작위로 반씩 나눔. 대조군도 반으로 나눠 서로 다른 반을 기준으로 씀
half = rng.integers(0, 2, size=len(pert))
labA = np.where(half == 0, pert, "__")
labB = np.where(half == 1, pert, "__")
mA, _ = group_means(labA, groups)
mB, _ = group_means(labB, groups)
lfcA = pd.DataFrame(mA[1:] - mA[0], index=perts, columns=genes)
lfcB = pd.DataFrame(mB[1:] - mB[0], index=perts, columns=genes)

# 반응 유전자: '단일' 교란들 사이에서 LFC 분산이 큰 상위 1000개. 이후 단계의 비교 공간으로 씀
# 이중 교란을 넣으면 4단계에서 정답 쪽 정보가 유전자 선택에 섞이므로 단일만 씀(SPEC 누수 금지 규칙)
single_names = [p for p in perts if len(split_targets(p)) == 1]
resp = lfc.loc[single_names].var(axis=0).sort_values(ascending=False).index[:1000]
pd.Series(resp).to_csv(RES / "response_genes.csv", index=False, header=["gene"])

meta = pd.DataFrame(index=perts)
meta["n_cells"] = ncell[1:].astype(int)
meta["kind"] = ["double" if len(split_targets(p)) == 2 else "single" for p in perts]
meta["magnitude"] = np.linalg.norm(lfc[resp].to_numpy(), axis=1)  # 반응 유전자 공간에서 서명의 크기
meta["split_half_r"] = [np.corrcoef(lfcA.loc[p, resp], lfcB.loc[p, resp])[0, 1] for p in perts]

# 표적 유전자 확인(CRISPRa는 표적을 '켜는' 방식이라 표적의 LFC가 양수여야 함)
# 표적 이름 중 일부는 원 논문 뒤로 공식 이름이 바뀌어 발현 행렬에는 새 이름으로 들어 있음(HGNC 기준)
ALIAS = {"C19orf26": "CBARP", "C3orf72": "FOXL2NB", "KIAA1804": "MAP3K21"}
rows = []
for p in perts:
    for g0 in split_targets(p):
        g = g0 if g0 in lfc.columns else ALIAS.get(g0, g0)
        if g in lfc.columns:
            in_p = pert == p
            gi = adata.var_names.get_loc(g)
            frac_p = (X[in_p, gi] > 0).mean()
            frac_c = (X[pert == "control", gi] > 0).mean()
            rows.append({"perturbation": p, "target": g0, "measured_as": g, "lfc": lfc.at[p, g], "frac_expr_pert": frac_p, "frac_expr_ctrl": frac_c})
        else:
            rows.append({"perturbation": p, "target": g0, "measured_as": None, "lfc": np.nan, "frac_expr_pert": np.nan, "frac_expr_ctrl": np.nan})
tg = pd.DataFrame(rows)
tg.to_csv(RES / "step2_target_gene_check.csv", index=False)
tg_single = tg[tg["perturbation"].isin(meta.index[meta["kind"] == "single"])]

print("[t-검정] 교란마다 대조군 대비 유의 유전자 수")
adata.obs["perturbation"] = adata.obs["perturbation"].astype("category")
sc.tl.rank_genes_groups(adata, "perturbation", reference="control", method="t-test", n_genes=adata.n_vars, pts=False)
r = adata.uns["rank_genes_groups"]
nde = {}
for p in perts:
    padj = np.asarray(r["pvals_adj"][p], dtype=float)
    l2 = np.asarray(r["logfoldchanges"][p], dtype=float)
    nde[p] = int(((padj < 0.05) & (np.abs(l2) > 0.5)).sum())
meta["n_de"] = pd.Series(nde)
meta.to_csv(RES / "step2_perturbation_meta.csv")

pd.concat({"full": lfc, "halfA": lfcA, "halfB": lfcB}).to_parquet(PSEUDO)

# 공통 반응: 어떤 유전자를 켜든 함께 나타나는 변화. 단일 교란 서명의 평균으로 봄
common_sig = lfc.loc[single_names, resp].mean()
single_corr = np.corrcoef(lfc.loc[single_names, resp].to_numpy())
# 공통 반응을 뺀 뒤에도 서명이 재현되는지(교란 고유 신호의 재현성) 확인함
cA, cB = lfcA.loc[single_names, resp].mean(), lfcB.loc[single_names, resp].mean()
meta["split_half_r_centered"] = np.nan
for p in single_names:
    meta.at[p, "split_half_r_centered"] = np.corrcoef(lfcA.loc[p, resp] - cA, lfcB.loc[p, resp] - cB)[0, 1]
meta.to_csv(RES / "step2_perturbation_meta.csv")

summary = {
    "common_signature_norm": float(np.linalg.norm(common_sig)),
    "single_signature_norm_median": float(meta.loc[single_names, "magnitude"].median()),
    "single_pairwise_corr_mean": float(single_corr[np.triu_indices(len(single_names), 1)].mean()),
    "common_signature_top_down": common_sig.sort_values().head(10).round(3).to_dict(),
    "common_signature_top_up": common_sig.sort_values(ascending=False).head(10).round(3).to_dict(),
    "split_half_r_centered_median_single": float(meta.loc[single_names, "split_half_r_centered"].median()),
    "weakest5_single": meta.loc[single_names].sort_values("magnitude").head(5)[["n_cells", "magnitude", "split_half_r", "n_de"]].round(3).to_dict(orient="index"),
    "n_single": int((meta.kind == "single").sum()),
    "n_double": int((meta.kind == "double").sum()),
    "single_targets_measured": int(tg_single["lfc"].notna().sum()),
    "single_targets_total": int(len(tg_single)),
    "single_targets_lfc_positive": int((tg_single["lfc"] > 0).sum()),
    "single_targets_lfc_gt_0.5": int((tg_single["lfc"] > 0.5).sum()),
    "target_lfc_median": float(tg_single["lfc"].median()),
    "split_half_r_median_single": float(meta.loc[meta.kind == "single", "split_half_r"].median()),
    "split_half_r_median_double": float(meta.loc[meta.kind == "double", "split_half_r"].median()),
    "n_de_median": float(meta["n_de"].median()),
    "n_de_top5": meta["n_de"].sort_values(ascending=False).head(5).to_dict(),
    "n_de_zero": int((meta["n_de"] == 0).sum()),
    "corr_ncells_vs_split_half_spearman": float(meta[["n_cells", "split_half_r"]].corr("spearman").iloc[0, 1]),
}
dump_json(summary, "step2_summary.json")
print(json.dumps(summary, ensure_ascii=False, indent=2))

# 그림 1: 표적 유전자 LFC (단일 교란)
t = tg_single.dropna(subset=["lfc"]).sort_values("lfc")
fig, ax = plt.subplots(figsize=(13, 3.8))
ax.bar(range(len(t)), t["lfc"], color=np.where(t["lfc"] > 0, "#3a6ea5", "#c44"))
ax.set_xticks(range(len(t)))
ax.set_xticklabels(t["target"], rotation=90, fontsize=6)
ax.axhline(0, color="k", lw=0.6)
ax.set_ylabel("표적 유전자 LFC (교란 - 대조군)")
ax.set_title("CRISPRa 확인: 단일 교란에서 표적 유전자 자신의 발현 변화")
savefig(fig, "step2_target_gene_lfc.png")

# 그림 2: 세포 수 vs 재현성, 세포 수 vs DE 유전자 수
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
for kind, color in [("single", "#3a6ea5"), ("double", "#d07a2b")]:
    m = meta[meta.kind == kind]
    axes[0].scatter(m["n_cells"], m["split_half_r"], s=12, alpha=0.7, color=color, label=kind)
    axes[1].scatter(m["n_cells"], m["n_de"] + 1, s=12, alpha=0.7, color=color, label=kind)
axes[0].set_xlabel("교란 하나당 세포 수"); axes[0].set_ylabel("split-half 상관 (반응 유전자 1000개)")
axes[0].set_title("서명의 재현성: 반으로 나눈 세포끼리 LFC 상관")
axes[1].set_yscale("log"); axes[1].set_xlabel("교란 하나당 세포 수"); axes[1].set_ylabel("유의 유전자 수 + 1")
axes[1].set_title("유의하게 변한 유전자 수 (padj<0.05, |log2FC|>0.5)")
for a in axes:
    a.legend()
savefig(fig, "step2_reproducibility_and_de.png")
