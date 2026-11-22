"""1단계: 데이터 점검(결측·이상값·편향)과 세포 필터, 정규화.

점검 항목은 results/data_audit.json에 숫자로 남김.
- 결측: obs 열별 NaN, 라벨 없는 세포, 라벨과 nperts 불일치, guide 배정 불확실(good_coverage=False), 다중 guide 형식
- 이상값: 세포당 UMI·검출 유전자·미토콘드리아 비율의 log 척도 중앙값 ± 5 MAD 밖 세포, 위쪽 UMI 극단(doublet 의심)
- 편향: 교란별 세포 수 불균형, gemgroup(10x 채널 묶음)별 대조군 비율과 교란 분포, 대조군의 gemgroup 간 발현 차이
그다음 SPEC 4절 규칙대로 세포·교란·유전자를 거르고 정규화본을 저장함.
"""
from common import FIG, PROC_H5AD, RAW_H5AD, RES, SEED, dump_json, plt, savefig, split_targets  # noqa: I001  (스레드 고정을 위해 먼저 import)

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import chi2_contingency

sc.settings.verbosity = 1
MIN_CELLS = 30
MAD_K = 5

adata = sc.read_h5ad(RAW_H5AD)
obs = adata.obs.copy()
obs["perturbation"] = obs["perturbation"].astype(str)
obs["n_targets"] = [len(split_targets(p)) for p in obs["perturbation"]]
audit = {"raw": {"n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars)}}

# 결측
na = obs.isna().sum()
guide_parts = obs["guide_id"].astype(str).str.split(";")
audit["missing"] = {
    "obs_nan_by_column": {k: int(v) for k, v in na.items() if v > 0},
    "unlabeled_cells": int((obs["perturbation"].isin(["", "nan", "None"])).sum()),
    "label_vs_nperts_mismatch": int((obs["n_targets"] != obs["nperts"].astype(int)).sum()),
    "good_coverage_false": int((~obs["good_coverage"].astype(bool)).sum()),
    # guide_id는 'A_B;A_B'처럼 두 부분으로 된 형식임. 두 부분이 다르면 다른 guide가 함께 잡힌 세포임
    # 끝의 '_1', '_2'는 같은 표적의 다른 guide 변이라서, 그것만 다른 경우와 표적 자체가 다른 경우를 나눠 셈
    "guide_id_parts_differ": int(((guide_parts.str.len() > 1) & (guide_parts.str[0] != guide_parts.str[-1])).sum()),
    "guide_id_parts_differ_in_target": int(((guide_parts.str.len() > 1)
        & (guide_parts.str[0].str.replace(r"_\d+$", "", regex=True) != guide_parts.str[-1].str.replace(r"_\d+$", "", regex=True))).sum()),
    "x_has_nan": bool(np.isnan(adata.X.data).any()) if sp.issparse(adata.X) else bool(np.isnan(adata.X).any()),
}

# 이상값(log 척도 MAD)
def mad_flags(x, upper_only=False):
    lx = np.log1p(x)
    med = np.median(lx)
    mad = np.median(np.abs(lx - med)) * 1.4826
    hi = lx > med + MAD_K * mad
    lo = np.zeros_like(hi) if upper_only else lx < med - MAD_K * mad
    return lo, hi, float(np.expm1(med - MAD_K * mad)), float(np.expm1(med + MAD_K * mad))

lo_u, hi_u, lu, hu = mad_flags(obs["ncounts"].to_numpy())
lo_g, hi_g, lg, hg = mad_flags(obs["ngenes"].to_numpy())
_, hi_m, _, hm = mad_flags(obs["percent_mito"].to_numpy(), upper_only=True)
audit["outliers"] = {
    "rule": f"log1p 척도 중앙값 ± {MAD_K}·MAD (미토콘드리아는 위쪽만)",
    "umi_bounds": [lu, hu], "genes_bounds": [lg, hg], "pct_mito_upper": hm,
    "umi_low": int(lo_u.sum()), "umi_high_doublet_suspect": int(hi_u.sum()),
    "genes_low": int(lo_g.sum()), "genes_high": int(hi_g.sum()), "pct_mito_high": int(hi_m.sum()),
    "umi_median": float(obs["ncounts"].median()), "genes_median": float(obs["ngenes"].median()),
    "pct_mito_median": float(obs["percent_mito"].median()),
}

# 필터 적용
keep = (obs["good_coverage"].astype(bool) & ~lo_u & ~hi_u & ~lo_g & ~hi_g & ~hi_m
        & (obs["n_targets"] == obs["nperts"].astype(int)) & ~obs["perturbation"].isin(["", "nan", "None"])).to_numpy().copy()
counts_after = obs.loc[keep, "perturbation"].value_counts()
small = counts_after[(counts_after < MIN_CELLS) & (counts_after.index != "control")]
keep &= ~obs["perturbation"].isin(small.index).to_numpy()
audit["filter"] = {
    "cells_removed": int((~keep).sum()), "cells_kept": int(keep.sum()),
    "perturbations_removed_lt_min_cells": small.to_dict(), "min_cells_rule": MIN_CELLS,
}

adata = adata[keep].copy()
obs = obs.loc[keep]
pc = obs["perturbation"].value_counts()
pc_np = pc.drop("control")
kind = obs.drop_duplicates("perturbation").set_index("perturbation")["n_targets"].map({0: "control", 1: "single", 2: "double"})

# 편향: 교란별 세포 수, gemgroup
tab = pd.crosstab(obs["perturbation"], obs["gemgroup"])
chi2, p, dof, _ = chi2_contingency(tab.to_numpy())
ctrl_frac = (obs["perturbation"] == "control").groupby(obs["gemgroup"]).mean()
cramers_v = float(np.sqrt(chi2 / (tab.to_numpy().sum() * (min(tab.shape) - 1))))
audit["bias"] = {
    "n_control_cells": int(pc.get("control", 0)),
    "n_perturbations": {k: int((kind == k).sum()) for k in ["single", "double"]},
    "cells_per_perturbation": {"min": int(pc_np.min()), "median": float(pc_np.median()), "max": int(pc_np.max()),
                               "max_over_min": float(pc_np.max() / pc_np.min()), "cv": float(pc_np.std() / pc_np.mean())},
    "top5_largest": pc_np.head(5).to_dict(), "top5_smallest": pc_np.tail(5).to_dict(),
    "gemgroup_cells": obs["gemgroup"].value_counts().sort_index().to_dict(),
    "gemgroup_control_fraction": ctrl_frac.round(4).to_dict(),
    "perturbation_x_gemgroup_chi2_p": float(p), "perturbation_x_gemgroup_cramers_v": cramers_v,
}

print("[정규화]")
targets = sorted({g for q in pc.index for g in split_targets(q)})
sc.pp.filter_genes(adata, min_cells=1)
detected = np.asarray((adata.X > 0).sum(0)).ravel()
ALIAS = {"C19orf26": "CBARP", "C3orf72": "FOXL2NB", "KIAA1804": "MAP3K21"}  # 옛 표적 이름 → 행렬 속 현재 이름
targets = sorted(set(targets) | {ALIAS[g] for g in targets if g in ALIAS})
gene_keep = (detected >= 0.01 * adata.n_obs) | adata.var_names.isin(targets)
adata = adata[:, gene_keep].copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
audit["genes"] = {"kept": int(adata.n_vars), "rule": "세포 1% 이상 검출 또는 표적 유전자",
                  "n_targets": len(targets), "targets_not_in_matrix": [g for g in targets if g not in ALIAS.values() and g not in adata.var_names and ALIAS.get(g) not in adata.var_names],
                  "target_aliases": ALIAS}

# 배치 효과: 대조군 세포만으로 gemgroup별 pseudo-bulk를 만들고 서로 상관을 봄.
# 교란 효과(아래 2단계 LFC)와 크기를 비교하려고 gemgroup 간 차이의 L2 크기도 남김
ctrl = adata[adata.obs["perturbation"].astype(str) == "control"]
gm = pd.DataFrame({g: np.asarray(ctrl[ctrl.obs["gemgroup"] == g].X.mean(0)).ravel() for g in sorted(ctrl.obs["gemgroup"].unique())},
                  index=adata.var_names)
overall = gm.mean(1)
batch_dev = (gm.sub(overall, axis=0)).pow(2).sum().pow(0.5)
audit["bias"]["control_gemgroup_pseudobulk_min_pearson"] = float(np.corrcoef(gm.T.to_numpy()).min())
audit["bias"]["control_gemgroup_deviation_l2"] = batch_dev.round(4).to_dict()

# 그림: QC 분포와 제거선
o_raw = sc.read_h5ad(RAW_H5AD, backed="r").obs
fig, axes = plt.subplots(1, 3, figsize=(14, 3.6))
for ax, col, bounds, title in [(axes[0], "ncounts", (lu, hu), "세포당 UMI"), (axes[1], "ngenes", (lg, hg), "세포당 검출 유전자"),
                               (axes[2], "percent_mito", (None, hm), "미토콘드리아 비율(%)")]:
    ax.hist(np.log1p(o_raw[col]), bins=80, color="#888")
    for b in bounds:
        if b is not None:
            ax.axvline(np.log1p(b), color="#c44", ls="--")
    ax.set_title(f"{title} (log1p), 빨간 선 = 제거 경계")
savefig(fig, "step1_qc_distributions.png")

fig, axes = plt.subplots(1, 2, figsize=(12, 3.8))
for k, color in [("single", "#3a6ea5"), ("double", "#d07a2b")]:
    axes[0].hist(pc_np[kind.reindex(pc_np.index) == k], bins=40, alpha=0.7, label=k, color=color)
axes[0].set_xlabel("교란 하나당 세포 수"); axes[0].set_ylabel("교란 종류 수")
axes[0].set_title(f"교란별 세포 수 (대조군 {pc.get('control', 0):,}개는 제외)"); axes[0].legend()
frac = tab.div(tab.sum(1), axis=0)
axes[1].boxplot([frac[g] for g in frac.columns], showfliers=False)
axes[1].axhline(1 / tab.shape[1], color="#c44", ls="--", label="균등 배분 기대값")
axes[1].set_xticks(range(1, tab.shape[1] + 1)); axes[1].set_xticklabels(frac.columns)
axes[1].set_xlabel("gemgroup"); axes[1].set_ylabel("교란별 세포 중 이 gemgroup 비율"); axes[1].legend()
axes[1].set_title("교란별 gemgroup 분포 (점선 근처면 고르게 배분됨)")
savefig(fig, "step1_balance.png")

print("[단일세포 UMAP: 대조군·일부 교란 포함 세포 2만 개 표본]")
rng = np.random.default_rng(SEED)
show = [s for s in ["control", "KLF1", "CEBPE", "CEBPA", "SPI1", "CBL", "BAK1", "TBX3_TBX2"] if s in pc.index]
pick = np.sort(rng.choice(adata.n_obs, 20000, replace=False))
sub = adata[pick].copy()
sc.pp.highly_variable_genes(sub, n_top_genes=2000)
sc.pp.pca(sub, n_comps=30, mask_var="highly_variable", random_state=SEED)
sc.pp.neighbors(sub, n_neighbors=15, random_state=SEED)
sc.tl.umap(sub, random_state=SEED)
xy = sub.obsm["X_umap"]
fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
axes[0].scatter(xy[:, 0], xy[:, 1], s=1, c="#ddd", rasterized=True)
cm = plt.get_cmap("tab10")
for i, s in enumerate(show):
    m = (sub.obs["perturbation"].astype(str) == s).to_numpy()
    axes[0].scatter(xy[m, 0], xy[m, 1], s=2 if s == "control" else 5, color=cm(i), label=f"{s} ({m.sum()})", rasterized=True)
axes[0].legend(markerscale=3, fontsize=7); axes[0].set_title("세포 하나가 점 하나. 일부 교란만 색칠")
for ax, gene, title in [(axes[1], "HBG1", "HBG1(태아 헤모글로빈, 적혈구 쪽)"), (axes[2], "MKI67", "MKI67(증식 표지)")]:
    if gene in sub.var_names:
        v = np.asarray(sub[:, gene].X.todense()).ravel()
        o = np.argsort(v)
        s_ = ax.scatter(xy[o, 0], xy[o, 1], s=1, c=v[o], cmap="viridis", rasterized=True)
        plt.colorbar(s_, ax=ax, label="log 발현")
    ax.set_title(title)
for ax in axes:
    ax.set_xticks([]); ax.set_yticks([])
savefig(fig, "step1_single_cell_umap.png")
audit["single_cell_pca_variance_ratio_top3"] = [float(x) for x in sub.uns["pca"]["variance_ratio"][:3]]

adata.obs = adata.obs[["perturbation", "nperts", "gemgroup", "ncounts", "ngenes", "percent_mito"]].copy()
adata.obs["perturbation"] = adata.obs["perturbation"].astype(str)
adata.var = adata.var[[]]
adata.uns = {}
adata.write_h5ad(PROC_H5AD)
pc.rename("n_cells").to_csv(RES / "step1_cells_per_perturbation.csv")
dump_json(audit, "data_audit.json")
import json
print(json.dumps(audit, ensure_ascii=False, indent=1, default=float)[:4000])
