"""전체 분석을 한 번에 실행함.

사용법
    python run_all.py            # 0~5단계 실행 + 결과 스냅샷 저장 + validate
    python run_all.py --twice    # 1~5단계를 두 번 실행해 재실행 일치(V11)까지 확인

스레드 수·해시 seed를 환경변수로 고정한 하위 프로세스에서 각 단계를 돌림.
매 실행이 끝나면 핵심 결과(요약 JSON과 예측 평가표)를 results/runs/run_N/에 복사해 둠.
"""
import argparse
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent

# 출력을 파이프·파일로 넘기면 Windows 가 콘솔 기본 인코딩(cp949)을 잡아 '—'·'−' 를
# 찍다가 UnicodeEncodeError 로 죽습니다. 판정이나 대조를 끝내기 전에 죽어도 종료 코드는
# 미달과 같은 숫자여서, 크래시가 판정으로 읽힙니다. 출력 인코딩을 utf-8 로 고정해 막습니다.
for _stream in (sys.stdout, sys.stderr):
    if hasattr(_stream, "reconfigure"):
        _stream.reconfigure(encoding="utf-8")
PY = sys.executable
ENV = {**os.environ, "PYTHONIOENCODING": "utf-8", "PYTHONHASHSEED": "0", "OMP_NUM_THREADS": "4",
       "OPENBLAS_NUM_THREADS": "4", "MKL_NUM_THREADS": "4", "NUMBA_NUM_THREADS": "4"}
STEPS = ["step1_audit_qc.py", "step2_pseudobulk.py", "step3_landscape.py", "step4_double_prediction.py", "step5_drug_connectivity.py"]
SNAP = ["data_audit.json", "step2_summary.json", "step3_summary.json", "step4_summary.json", "step5_summary.json",
        "step4_prediction_eval.csv", "response_genes.csv", "step3_clusters.csv"]


def run(script):
    t = time.time()
    print(f"\n===== {script} =====", flush=True)
    subprocess.run([PY, script], cwd=ROOT / "scripts", env=ENV, check=True)
    print(f"----- {script} 완료 ({time.time() - t:.0f}초)", flush=True)


def snapshot():
    runs = ROOT / "results" / "runs"
    runs.mkdir(parents=True, exist_ok=True)
    n = len([p for p in runs.iterdir() if p.is_dir()]) + 1
    dst = runs / f"run_{n}"
    dst.mkdir()
    for f in SNAP:
        shutil.copy(ROOT / "results" / f, dst / f)
    print(f"스냅샷 저장: results/runs/run_{n}")


ap = argparse.ArgumentParser()
ap.add_argument("--twice", action="store_true")
args = ap.parse_args()

run("step0_fetch.py")
for _ in range(2 if args.twice else 1):
    for s in STEPS:
        run(s)
    snapshot()
subprocess.run([PY, str(ROOT / "validate.py")], cwd=ROOT, env=ENV, check=False)
