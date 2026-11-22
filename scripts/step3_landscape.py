"""3단계: 단일 교란 서명끼리 비교해 '비슷한 결과를 내는 유전자 묶음(프로그램)'을 찾음.

- 재현성이 낮은(split-half r < 0.3) 약한 교란은 군집에서 뺌. 잡음끼리는 아무렇게나 묶이기 때문임
- 공통 반응(모든 단일 교란 서명의 평균)을 빼고 교란 고유 서명으로 비교함.
  빼지 않으면 대부분 교란이 공통 반응 하나로 묶여 프로그램이 안 보임(원 서명과 비교 그림을 같이 남김)
- 고유 서명을 단위 길이로 맞춘 뒤 Ward 계층적 군집 10개 → 군집별 평균 서명
- 군집 평균 고유 서명의 상위 증가·감소 유전자로 경로 농축 분석(MSigDB Hallmark, GO BP)을 함
- 분화 표지 유전자(적혈구·거핵구·과립구)가 군집별로 움직이는 방향을 원 LFC로 열지도에 그림
"""
from common import DATA, PSEUDO, RES, SEED, dump_json, plt, savefig  # noqa: I001

import json

import gseapy as gp
import numpy as np
import pandas as pd
import umap
from scipy.cluster.hierarchy import fcluster, leaves_list, linkage
from scipy.spatial.distance import squareform

lfc = pd.read_parquet(PSEUDO).loc["full"]
meta = pd.read_csv(RES / "step2_perturbation_meta.csv", index_col=0)
resp = pd.read_csv(RES / "response_genes.csv")["gene"].tolist()

single = meta[meta.kind == "single"]
strong = single[single.split_half_r >= 0.3].index.tolist()
weak = single[single.split_half_r < 0.3].index.tolist()
print(f"단일 교란 {len(single)}종 중 재현성 충분 {len(strong)}종, 약함 {len(weak)}종")

common_sig = lfc.loc[single.index, resp].mean()           # 공통 반응
S_raw = lfc.loc[strong, resp]
S = S_raw - common_sig                                     # 교란 고유 서명
C_raw = np.corrcoef(S_raw.to_numpy())
C = np.corrcoef(S.to_numpy())
iu = np.triu_indices(len(strong), 1)

N_CLUST = 10
U = S.to_numpy() / np.linalg.norm(S.to_numpy(), axis=1, keepdims=True)  # 크기 말고 방향으로 묶기 위해 단위 길이로 맞춤
Z = linkage(U, method="ward")
cl = fcluster(Z, t=N_CLUST, criterion="maxclust")
clusters = pd.Series(cl, index=strong, name="cluster")
order = leaves_list(Z)

# 비교용: 원 서명으로 같은 군집을 했을 때 군집 크기
Z_raw = linkage(squareform(np.clip(1 - C_raw, 0, None) * (1 - np.eye(len(strong))), checks=False), method="average")
raw_sizes = sorted(np.bincount(fcluster(Z_raw, t=N_CLUST, criterion="maxclust"))[1:].tolist(), reverse=True)

# 그림 1: 원 서명 vs 고유 서명 상관 열지도(같은 순서)
fig, axes = plt.subplots(1, 2, figsize=(20, 9.5))
lab = [f"{strong[i]} [{cl[i]}]" for i in order]
for ax, M, title in [(axes[0], C_raw, f"원 서명 상관 (평균 {C_raw[iu].mean():.2f})"),
                     (axes[1], C, f"공통 반응을 뺀 고유 서명 상관 (평균 {C[iu].mean():.2f})")]:
    im = ax.imshow(M[np.ix_(order, order)], cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(len(order))); ax.set_xticklabels(lab, rotation=90, fontsize=5)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(lab, fontsize=5)
    ax.set_title(title + " — 괄호 안은 고유 서명 기준 군집 번호", fontsize=10)
plt.colorbar(im, ax=axes, shrink=0.5, label="서명 간 Pearson 상관")
from common import FIG
fig.savefig(FIG / "step3_signature_correlation.png", bbox_inches="tight")
plt.close(fig)
print("  그림 저장: figures/step3_signature_correlation.png")

# 그림 2: UMAP(교란 하나가 점 하나)
emb = umap.UMAP(n_neighbors=10, min_dist=0.3, metric="correlation", random_state=SEED).fit_transform(U)
fig, ax = plt.subplots(figsize=(8, 6.5))
cmap = plt.get_cmap("tab10")
for k in sorted(set(cl)):
    m = cl == k
    ax.scatter(emb[m, 0], emb[m, 1], s=40, color=cmap((k - 1) % 10), label=f"군집 {k}")
for i, p in enumerate(strong):
    ax.annotate(p, emb[i], fontsize=6, alpha=0.8)
ax.legend(fontsize=8)
ax.set_xticks([]); ax.set_yticks([])
ax.set_title("교란 고유 서명 UMAP: 가까울수록 세포에 비슷한 변화를 일으킴")
savefig(fig, "step3_perturbation_umap.png")

# 경로 농축: 군집 평균 서명의 상위 증가 100개 유전자
libs = {name: json.load(open(DATA / "genesets" / f"{name}.json", encoding="utf-8")) for name in ["MSigDB_Hallmark_2020", "GO_Biological_Process_2023"]}
background = lfc.columns.tolist()
rows = []
cluster_info = {}
for k in sorted(set(cl)):
    members = clusters.index[clusters == k].tolist()
    mean_sig = (lfc.loc[members] - lfc.loc[single.index].mean()).mean()  # 고유 서명 평균(전체 유전자)
    up = mean_sig.sort_values(ascending=False).index[:100].tolist()
    dn = mean_sig.sort_values().index[:100].tolist()
    cluster_info[int(k)] = {"members": members, "top_up": up[:15], "top_down": dn[:15]}
    for name, gs in libs.items():
        for direction, genes in [("up", up), ("down", dn)]:
            try:
                enr = gp.enrich(gene_list=genes, gene_sets=gs, background=background, outdir=None, verbose=False).results
            except Exception as e:  # 겹치는 유전자가 없으면 gseapy가 오류를 냄
                print("enrich 실패", k, name, direction, e)
                continue
            enr = enr.sort_values("Adjusted P-value").head(5)
            for _, r in enr.iterrows():
                rows.append({"cluster": int(k), "library": name, "direction": direction, "term": r["Term"],
                             "overlap": r["Overlap"], "padj": r["Adjusted P-value"]})
enr_df = pd.DataFrame(rows)
enr_df.to_csv(RES / "step3_cluster_enrichment.csv", index=False)

# 그림 3: 분화 표지 열지도
markers = {
    "적혈구": ["HBG1", "HBG2", "HBZ", "HBA1", "GYPA", "TFRC", "ALAS2"],
    "거핵구": ["ITGA2B", "PF4", "GP9", "PPBP", "GP1BA"],
    "과립구·골수": ["LYZ", "ITGAM", "CD33", "S100A8", "S100A9", "MPO", "CSF3R", "LST1"],
    "세포주기": ["MKI67", "TOP2A", "CCNB1", "HIST1H4C"],
}
mk = [(grp, g) for grp, gs in markers.items() for g in gs if g in lfc.columns]
cl_order = sorted(set(cl))
M = np.array([[lfc.loc[clusters.index[clusters == k], g].mean() for g in [x[1] for x in mk]] for k in cl_order])
fig, ax = plt.subplots(figsize=(12, 3.8))
vmax = np.nanpercentile(np.abs(M), 98)
im = ax.imshow(M, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
ax.set_xticks(range(len(mk))); ax.set_xticklabels([f"{g}\n({grp})" for grp, g in mk], rotation=90, fontsize=7)
ax.set_yticks(range(len(cl_order)))
ax.set_yticklabels([f"군집 {k}: " + ",".join(cluster_info[k]["members"][:4]) + ("…" if len(cluster_info[k]["members"]) > 4 else "") for k in cl_order], fontsize=7)
plt.colorbar(im, ax=ax, label="평균 LFC")
ax.set_title("군집별 분화 표지 유전자 변화")
savefig(fig, "step3_marker_heatmap.png")

clusters.to_csv(RES / "step3_clusters.csv")
dump_json({"n_strong": len(strong), "n_weak": len(weak), "weak": weak,
           "mean_pairwise_corr_raw": float(C_raw[iu].mean()), "mean_pairwise_corr_specific": float(C[iu].mean()),
           "raw_average_linkage_cluster_sizes": raw_sizes,
           "specific_ward_cluster_sizes": sorted(np.bincount(cl)[1:].tolist(), reverse=True),
           "clusters": cluster_info}, "step3_summary.json")
for k in cl_order:
    print(f"군집 {k}: {cluster_info[k]['members']}")
    print("   up:", cluster_info[k]["top_up"][:10])
    e = enr_df[(enr_df.cluster == k) & (enr_df.direction == "up")].head(4)
    for _, r in e.iterrows():
        print(f"   [{r.library[:6]}] {r.term} padj={r.padj:.2g}")
