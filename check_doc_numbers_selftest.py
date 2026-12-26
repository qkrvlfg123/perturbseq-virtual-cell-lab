"""문서 수치 대조의 역방향 시험: 일부러 틀리게 바꾸고 대조가 실패하는지 봅니다.

통과만 확인하면 대조가 아무것도 보고 있지 않아도 모릅니다. 저장소를 임시 폴더로 복사해 한 군데씩
바꾸고 `check_doc_numbers.py`를 돌려 **실패해야 할 때 실패하는지** 확인합니다. 정규식이 느슨해
엉뚱한 자리를 집는 경우를 이 시험이 잡습니다(처음 쓴 소수 정규식 열세 개가 문장 끝 마침표까지
집었고, 그것을 이 방식으로 찾았습니다).

잡혀야 하는 사례가 잡히지 않으면 종료 코드 1을 돌려줍니다. 잡히지 않는 것이 맞는 사례는 근거를
적어 둡니다(결과 파일에 출처가 없는 자리).

    python check_doc_numbers.py --selftest
"""
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent

# 출력을 파이프·파일로 넘기면 Windows 가 콘솔 기본 인코딩(cp949)을 잡아 '—'·'−' 를
# 찍다가 UnicodeEncodeError 로 죽습니다. 판정이나 대조를 끝내기 전에 죽어도 종료 코드는
# 미달과 같은 숫자여서, 크래시가 판정으로 읽힙니다. 출력 인코딩을 utf-8 로 고정해 막습니다.
for _stream in (sys.stdout, sys.stderr):
    if hasattr(_stream, "reconfigure"):
        _stream.reconfigure(encoding="utf-8")
COPY = ["README.md", "SUMMARY.md", "check_doc_numbers.py", "check_doc_numbers_selftest.py", "results"]


def sub(rel, old, new):
    """파일에서 문자열 하나를 바꿉니다. 그 문자열이 정확히 한 번 나와야 합니다."""
    def apply(d):
        f = d / rel
        text = f.read_text(encoding="utf-8")
        n = text.count(old)
        if n != 1:
            raise AssertionError(f"{rel} 에서 '{old[:30]}' 이 {n}번 나옵니다(1번이어야 바꿀 수 있습니다)")
        f.write_text(text.replace(old, new), encoding="utf-8", newline="\n")
    return apply


def edit_json(rel, fn):
    def apply(d):
        f = d / rel
        data = json.loads(f.read_text(encoding="utf-8"))
        fn(data)
        f.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8", newline="\n")
    return apply


# (번호, 무엇을 바꾸는지, 바꾸는 방법, 잡혀야 하는지)
CASES = [
    ("C01", "README 의 덧셈 예측 r", sub("README.md", "덧셈 **r 0.910**", "덧셈 **r 0.920**"), True),
    ("C02", "결과 파일의 덧셈 예측 r",
     edit_json("results/step4_summary.json", lambda d: d["median_metrics"]["덧셈 A+B"].update(r_all=0.88)), True),
    ("C03", "결과 파일의 천장 r",
     edit_json("results/step4_summary.json", lambda d: d["median_metrics"]["천장(다른 절반)"].update(r_all=0.96)), True),
    ("C04", "SUMMARY 의 기준선 r", sub("SUMMARY.md", "평균 서명 r 0.670", "평균 서명 r 0.680"), True),
    ("C05", "결과 파일의 전역 알파",
     edit_json("results/step4_summary.json", lambda d: d.update(alpha_global=0.75)), True),
    ("C06", "제외한 세포 수",
     edit_json("results/data_audit.json", lambda d: d["filter"].update(cells_removed=7100)), True),
    ("C07", "guide 배정 불확실 수",
     edit_json("results/data_audit.json", lambda d: d["missing"].update(good_coverage_false=6000)), True),
    ("C08", "필터 후 세포 수",
     edit_json("results/data_audit.json", lambda d: d["filter"].update(cells_kept=104000)), True),
    ("C09", "단일 교란 종수",
     edit_json("results/data_audit.json", lambda d: d["bias"]["n_perturbations"].update(single=110)), True),
    ("C10", "대조군 세포 수",
     edit_json("results/data_audit.json", lambda d: d["bias"].update(n_control_cells=11000)), True),
    ("C11", "유전자 수", edit_json("results/data_audit.json", lambda d: d["genes"].update(kept=12000)), True),
    ("C12", "교란당 세포 최대값",
     edit_json("results/data_audit.json", lambda d: d["bias"]["cells_per_perturbation"].update(max=2000)), True),
    ("C13", "Cramér V",
     edit_json("results/data_audit.json",
               lambda d: d["bias"].update(perturbation_x_gemgroup_cramers_v=0.21)), True),
    ("C14", "켜진 표적 수", edit_json("results/step2_summary.json",
                                lambda d: d.update(single_targets_lfc_positive=99)), True),
    ("C15", "split-half 재현성",
     edit_json("results/step2_summary.json", lambda d: d.update(split_half_r_median_single=0.95)), True),
    ("C16", "공통 반응 제거 후 재현성",
     edit_json("results/step2_summary.json", lambda d: d.update(split_half_r_centered_median_single=0.80)), True),
    ("C17", "평균 상관 제거 전",
     edit_json("results/step3_summary.json", lambda d: d.update(mean_pairwise_corr_raw=0.35)), True),
    ("C18", "평균 상관 제거 후",
     edit_json("results/step3_summary.json", lambda d: d.update(mean_pairwise_corr_specific=0.05)), True),
    ("C19", "검증 보고서에서 기준 한 줄을 지움",
     sub("results/validation_report.md",
         "| V05 | 대조군 크기 | **PASS** | 대조군 세포 11,175개 (기준 ≥ 5,000) |\n", ""), True),
    ("C20", "검증 보고서 표와 꼬리말을 어긋나게",
     sub("results/validation_report.md", "PASS 11개, FAIL 0개", "PASS 12개, FAIL 0개"), True),
    ("C21", "SUMMARY 의 PASS 수", sub("SUMMARY.md", "PASS 11개, FAIL 0개", "PASS 10개, FAIL 0개"), True),
    ("C22", "고유 질의의 서로 다른 약",
     edit_json("results/step5_summary.json",
               lambda d: d["specificity"]["[고유]"].update(n_distinct_drugs=90)), True),
    ("C23", "양성 대조 순위",
     edit_json("results/step5_summary.json",
               lambda d: d["retinoid_ranks(1=가장 모방)"]["CEBPE [고유]"].update(Tamibarotene=10)), True),
    ("C24", "약물 서명 수", edit_json("results/step5_summary.json", lambda d: d.update(n_drugs=6000)), True),
    ("C25", "README 와 SUMMARY 가 서로 어긋나게(천장만 README 에서 바꿈)",
     sub("README.md", "천장 **r 0.941**", "천장 **r 0.950**"), True),
    ("C26", "대조 불가로 선언한 자리의 문장을 바꿈",
     sub("README.md", "약 700MB", "대략 700메가"), True),
    ("C27", "대조 불가로 선언한 값 자체(원본 파일 크기)",
     sub("README.md", "약 700MB", "약 900MB"), False),
    # 결과 파일에 출처가 없다고 선언한 자리입니다. 바꿔도 걸리지 않는 것이 맞습니다.
    ("C28", "실행 시간", sub("README.md", "약 15~20분", "약 5~10분"), False),
    # 컴퓨터마다 다른 값이라 결과 파일에 없습니다.
]


def main():
    results = []
    for cid, what, mutate, should in CASES:
        with tempfile.TemporaryDirectory(prefix="perturbseq-doc-") as tmp:
            d = Path(tmp)
            for rel in COPY:
                src = ROOT / rel
                if src.is_dir():
                    shutil.copytree(src, d / rel)
                else:
                    shutil.copy2(src, d / rel)
            try:
                mutate(d)
            except AssertionError as e:
                results.append((cid, f"{what} — 바꾸지 못함: {e}", False, should))
                continue
            r = subprocess.run([sys.executable, str(d / "check_doc_numbers.py")],
                               capture_output=True, text=True, encoding="utf-8", errors="replace")
            results.append((cid, what, r.returncode != 0, should))

    width = max(len(w) for _, w, _, _ in results) + 2
    print("역방향 시험 — 일부러 바꾸고 문서 수치 대조가 실패하는지 확인\n")
    wrong = 0
    for cid, what, caught, should in results:
        if caught != should:
            wrong += 1
        mark = " " if caught == should else "!"
        note = "" if should else " (잡히지 않는 것이 맞음)"
        print(f"{mark} {cid}  {what:<{width}} {'잡힘' if caught else '안 잡힘'}{note}")

    expected = sum(1 for c in CASES if c[3])
    caught_n = sum(1 for r in results if r[2])
    print(f"\n{len(CASES)}개 중 {caught_n}개를 대조가 잡아냈습니다(잡혀야 하는 것 {expected}개). 기대와 다른 사례 {wrong}개.")
    if wrong:
        print("기대와 다른 사례가 있습니다. 대조가 보고 있어야 할 것을 놓치고 있습니다. (종료 코드 1)")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
