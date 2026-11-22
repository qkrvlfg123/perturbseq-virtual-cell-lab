"""4단계: 단일 교란 결과만 보고 이중 교란 결과를 맞히는 정도를 시험함('가상 세포'의 가장 작은 형태).

평가 설계
- 정답: 이중 교란 세포의 절반(halfA)으로 만든 LFC
- 천장(noise ceiling): 같은 이중 교란의 나머지 절반(halfB)으로 halfA를 맞힌 점수. 어떤 모델도 이보다 잘하기 어려움
- 예측 방법
  1) 무변화: LFC = 0 (교란해도 아무 일 없다고 가정)
  2) 평균 서명: 모든 단일 교란 서명의 평균 (교란 공통 반응만 안다고 가정)
  3) 덧셈: 단일 A + 단일 B
  3') 공통 반응 1회 덧셈: A + B − μ (μ = 단일 교란 평균 서명). '어떤 유전자를 켜든 생기는 공통 반응은
      두 번 켜도 한 번만 생긴다'는 가설을 시험함
  4) 보정 덧셈: α·(A + B), α는 '그 쌍을 뺀 나머지 쌍'에서만 추정함(leave-one-pair-out)
- 지표: 반응 유전자 1000개 위 Pearson r, 그 쌍에서 가장 크게 변한 20개 유전자(halfB 기준) 위 Pearson r, MSE

유전 상호작용(Norman et al. 2019 방식의 단순화)
- 관찰된 이중 서명 ≈ c1·A + c2·B 를 쌍마다 최소제곱으로 맞춤(서술용, 예측 아님)
- 순수 덧셈이면 c1 = c2 = 1 (c1+c2 = 2). c1+c2 > 2 이면 시너지 쪽, < 2 이면 완충(buffering) 쪽,
  잔차가 크면(R² 낮음) 덧셈으로 설명 안 되는 새 효과(neomorphic). 한쪽 계수만 크면 그 유전자가 우세(dominant)
"""
from common import PSEUDO, RES, plt, savefig, split_targets  # noqa: I001

import json

import numpy as np
import pandas as pd


P = pd.read_parquet(PSEUDO)
full, hA, hB = P.loc["full"], P.loc["halfA"], P.loc["halfB"]
meta = pd.read_csv(RES / "step2_perturbation_meta.csv", index_col=0)
resp = pd.read_csv(RES / "response_genes.csv")["gene"].tolist()

singles = set(meta.index[meta.kind == "single"])
doubles = [p for p in meta.index[meta.kind == "double"] if all(t in singles for t in split_targets(p))]
print(f"이중 교란 {int((meta.kind == 'double').sum())}종 중 두 단일 교란이 모두 있는 쌍 {len(doubles)}종")

A = {d: full.loc[split_targets(d)[0], resp].to_numpy() for d in doubles}
B = {d: full.loc[split_targets(d)[1], resp].to_numpy() for d in doubles}
obsA = {d: hA.loc[d, resp].to_numpy() for d in doubles}
obsB = {d: hB.loc[d, resp].to_numpy() for d in doubles}
obsF = {d: full.loc[d, resp].to_numpy() for d in doubles}
mean_single = full.loc[sorted(singles), resp].mean().to_numpy()

# 보정 덧셈의 α: 한 쌍을 뺀 나머지에서 obs ≈ α(A+B) 최소제곱
num = {d: float(obsF[d] @ (A[d] + B[d])) for d in doubles}
den = {d: float((A[d] + B[d]) @ (A[d] + B[d])) for d in doubles}
tot_num, tot_den = sum(num.values()), sum(den.values())
alpha = {d: (tot_num - num[d]) / (tot_den - den[d]) for d in doubles}
pd.Series(alpha, name="alpha").to_csv(RES / "step4_alpha_leave_one_pair_out.csv")


def pr(x, y):
    if np.std(x) == 0 or np.std(y) == 0:
        return np.nan
    return float(np.corrcoef(x, y)[0, 1])


rows = []
for d in doubles:
    y = obsA[d]
    top = np.argsort(-np.abs(obsB[d]))[:20]  # 평가 유전자는 정답(halfA)이 아닌 halfB로 고름
    preds = {
        "무변화": np.zeros_like(y),
        "평균 서명": mean_single,
        "덧셈 A+B": A[d] + B[d],
        "공통 반응 1회 덧셈 A+B−μ": A[d] + B[d] - mean_single,
        "보정 덧셈 α(A+B)": alpha[d] * (A[d] + B[d]),
        "천장(다른 절반)": obsB[d],
    }
    for name, yhat in preds.items():
        rows.append({"pair": d, "method": name, "r_all": pr(yhat, y), "r_top20": pr(yhat[top], y[top]),
                     "mse": float(np.mean((yhat - y) ** 2))})
ev = pd.DataFrame(rows)
ev.to_csv(RES / "step4_prediction_eval.csv", index=False)
order = ["무변화", "평균 서명", "덧셈 A+B", "공통 반응 1회 덧셈 A+B−μ", "보정 덧셈 α(A+B)", "천장(다른 절반)"]
tab = ev.groupby("method")[["r_all", "r_top20", "mse"]].median().loc[order]
print(tab.round(3))

# 유전 상호작용 분해
gi = []
for d in doubles:
    Xab = np.column_stack([A[d], B[d]])
    y = obsF[d]
    coef, *_ = np.linalg.lstsq(Xab, y, rcond=None)
    fit = Xab @ coef
    r2 = 1 - np.sum((y - fit) ** 2) / np.sum((y - y.mean()) ** 2)
    a_name, b_name = split_targets(d)
    gi.append({"pair": d, "A": a_name, "B": b_name, "c1": coef[0], "c2": coef[1], "c_sum": coef.sum(), "r2_linear": r2,
               "r_additive": pr(A[d] + B[d], y), "mag_A": np.linalg.norm(A[d]), "mag_B": np.linalg.norm(B[d]),
               "mag_obs": np.linalg.norm(y), "mag_ratio_obs_vs_add": np.linalg.norm(y) / np.linalg.norm(A[d] + B[d]),
               "split_half_r": meta.at[d, "split_half_r"]})
gi = pd.DataFrame(gi).set_index("pair")
gi["dominance_log2"] = np.log2(np.abs(gi.c1) / np.abs(gi.c2))
gi.to_csv(RES / "step4_genetic_interactions.csv")

reliable = gi[gi.split_half_r >= 0.5]
syn = reliable.sort_values("c_sum", ascending=False).head(8)
buf = reliable.sort_values("c_sum").head(8)
neo = reliable.sort_values("r2_linear").head(8)
dom = reliable.reindex(reliable.dominance_log2.abs().sort_values(ascending=False).index).head(8)

summary = {
    "n_doubles_evaluable": len(doubles),
    "n_reliable_doubles(split_half_r>=0.5)": int(len(reliable)),
    "median_metrics": tab.round(4).to_dict(orient="index"),
    "frac_pairs_additive_beats_mean_r_all": float((ev[ev.method == "덧셈 A+B"].set_index("pair").r_all > ev[ev.method == "평균 서명"].set_index("pair").r_all).mean()),
    "alpha_global": tot_num / tot_den,
    "c_sum_median": float(gi.c_sum.median()),
    "r2_linear_median": float(gi.r2_linear.median()),
    "top_synergy": syn[["c1", "c2", "c_sum", "r2_linear"]].round(3).to_dict(orient="index"),
    "top_buffering": buf[["c1", "c2", "c_sum", "r2_linear"]].round(3).to_dict(orient="index"),
    "top_neomorphic(low_r2)": neo[["c1", "c2", "c_sum", "r2_linear"]].round(3).to_dict(orient="index"),
    "top_dominant": dom[["c1", "c2", "dominance_log2", "r2_linear"]].round(3).to_dict(orient="index"),
}

# 덧셈으로 설명 안 되는 쌍에서 가장 크게 어긋난 유전자 목록
worst = neo.index[0]
resid = pd.Series(obsF[worst] - (A[worst] + B[worst]), index=resp)
summary["worst_pair"] = worst
summary["worst_pair_top_residual_genes"] = resid.reindex(resid.abs().sort_values(ascending=False).index).head(12).round(3).to_dict()
json.dump(summary, open(RES / "step4_summary.json", "w", encoding="utf-8"), ensure_ascii=False, indent=2, default=float)
print(json.dumps({k: v for k, v in summary.items() if k.startswith(("n_", "alpha", "c_sum", "r2", "frac", "worst"))}, ensure_ascii=False, indent=2, default=float))

# 그림 1: 방법별 점수 분포
fig, axes = plt.subplots(1, 2, figsize=(14, 4.4))
for ax, col, title in [(axes[0], "r_all", "반응 유전자 1000개 위 Pearson r"), (axes[1], "r_top20", "가장 크게 변한 20개 유전자 위 Pearson r")]:
    data = [ev.loc[ev.method == m, col].dropna() for m in order[1:]]
    ax.boxplot(data, showfliers=False)
    for i, dd in enumerate(data):
        ax.scatter(np.random.default_rng(i).normal(i + 1, 0.06, len(dd)), dd, s=6, alpha=0.4)
    ax.set_xticks(range(1, len(order))); ax.set_xticklabels(order[1:], rotation=15, fontsize=8)
    ax.set_title(title)
    ax.axhline(0, color="k", lw=0.5)
fig.suptitle(f"이중 교란 {len(doubles)}쌍 예측 비교 (무변화는 상관이 정의되지 않아 제외)")
savefig(fig, "step4_prediction_methods.png")

# 그림 2: 예시 쌍 — 덧셈이 잘 맞는 쌍 / 안 맞는 쌍
best = reliable.sort_values("r2_linear", ascending=False).index[0]
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
for ax, d in [(axes[0], best), (axes[1], worst)]:
    ax.scatter(A[d] + B[d], obsF[d], s=6, alpha=0.5)
    lim = np.max(np.abs(np.concatenate([A[d] + B[d], obsF[d]])))
    ax.plot([-lim, lim], [-lim, lim], "k--", lw=0.7)
    ax.set_xlabel("덧셈 예측 A+B"); ax.set_ylabel("관찰된 이중 교란 LFC")
    ax.set_title(f"{d}\n선형 R²={gi.at[d, 'r2_linear']:.2f}, c1={gi.at[d, 'c1']:.2f}, c2={gi.at[d, 'c2']:.2f}")
savefig(fig, "step4_additive_examples.png")

# 그림 3: c1-c2 지도
fig, ax = plt.subplots(figsize=(7, 6))
s = ax.scatter(reliable.c1, reliable.c2, c=reliable.r2_linear, cmap="viridis", s=25)
plt.colorbar(s, ax=ax, label="선형 R² (낮을수록 덧셈으로 설명 안 됨)")
ax.plot([0.2, 1.8], [1.8, 0.2], "r:", lw=0.8, label="c1+c2=2 (덧셈과 같은 전체 크기)")
ax.scatter([1], [1], marker="*", s=250, color="red", zorder=5, label="순수 덧셈 (1, 1)")
ax.axhline(0, color="k", lw=0.4); ax.axvline(0, color="k", lw=0.4)
for d in set(syn.index[:3]) | set(neo.index[:3]) | set(dom.index[:3]):
    ax.annotate(d, (reliable.at[d, "c1"], reliable.at[d, "c2"]), fontsize=7)
ax.set_xlabel("c1 (첫 번째 유전자 서명의 가중치)"); ax.set_ylabel("c2 (두 번째 유전자 서명의 가중치)")
ax.legend(fontsize=8)
ax.set_title("유전 상호작용 지도: 관찰 ≈ c1·A + c2·B")
savefig(fig, "step4_interaction_map.png")
