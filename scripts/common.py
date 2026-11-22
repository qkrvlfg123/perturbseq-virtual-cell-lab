"""여러 단계가 같이 쓰는 경로·그림 설정·작은 함수 모음임.

스레드 수와 해시 seed는 numpy를 불러오기 전에 고정해야 효과가 있어서 이 파일 맨 위에서 정함.
각 단계 스크립트는 이 모듈을 가장 먼저 import함.
"""
import os

for _k in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"]:
    os.environ.setdefault(_k, "4")
os.environ.setdefault("PYTHONHASHSEED", "0")

import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
# 큰 원본·중간 파일은 PSV_DATA 환경변수로 프로젝트 밖에 둘 수 있음(OneDrive 동기화 회피용)
DATA = Path(os.environ["PSV_DATA"]) if os.environ.get("PSV_DATA") else ROOT / "data"
FIG = ROOT / "figures"
RES = ROOT / "results"
FIG.mkdir(exist_ok=True)
RES.mkdir(exist_ok=True)

LOCKS = ROOT / "locks"
GENESETS = DATA / "genesets"
RAW_H5AD = DATA / "norman2019.h5ad"          # scPerturb 정리본 원본임
PROC_H5AD = DATA / "norman2019_lognorm.h5ad"  # step1에서 만드는 정규화본임
PSEUDO = RES / "pseudobulk_lfc.parquet"       # step2에서 만드는 교란별 LFC 표임

plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 120

SEED = 0


def split_targets(pert: str) -> list[str]:
    """'KLF1_MAP2K6' 같은 이중 교란 이름을 표적 유전자 목록으로 나눔."""
    if pert == "control":
        return []
    return [g for g in pert.split("_") if g and g != "ctrl"]


def savefig(fig, name: str):
    fig.tight_layout()
    fig.savefig(FIG / name, bbox_inches="tight")
    plt.close(fig)
    print(f"  그림 저장: figures/{name}")


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def dump_json(obj, name: str):
    json.dump(obj, open(RES / name, "w", encoding="utf-8"), ensure_ascii=False, indent=2, default=float)
