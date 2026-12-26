"""README.md와 SUMMARY.md에 적은 숫자를 results/의 결과 파일과 대조합니다.

두 문서의 수치는 results/*.json 과 results/validation_report.md 의 값을 글로 옮겨 적은 것입니다.
분석을 다시 돌리거나 기준을 고치고 문서를 그대로 두면 두 곳이 어긋난 채 남습니다.

대조 방식: "그 숫자가 문서 어딘가에 있는지"가 아니라 항목별로 **같은 자리를 뽑아** 실제 값과
비교합니다. 한 수치가 두 문서에 적혀 있으면 둘 다 뽑아 서로 같은지도 봅니다.

하나라도 어긋나면 종료 코드 1을 돌려줍니다. 결과 파일에 출처가 없어 대조할 수 없는 자리는
UNCHECKABLE 에 근거를 적어 선언하고 통과로 세지 않습니다. 근거 없이 건너뛴 자리가 있으면
종료 코드 2를 돌려줍니다.

    python check_doc_numbers.py
    python check_doc_numbers.py --selftest   # 일부러 틀리게 바꾸고 이 대조가 실패하는지
"""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent

# 출력을 파이프·파일로 넘기면 Windows 가 콘솔 기본 인코딩(cp949)을 잡아 '—'·'−' 를
# 찍다가 UnicodeEncodeError 로 죽습니다. 판정이나 대조를 끝내기 전에 죽어도 종료 코드는
# 미달과 같은 숫자여서, 크래시가 판정으로 읽힙니다. 출력 인코딩을 utf-8 로 고정해 막습니다.
for _stream in (sys.stdout, sys.stderr):
    if hasattr(_stream, "reconfigure"):
        _stream.reconfigure(encoding="utf-8")
RES = ROOT / "results"


def read_text(rel):
    return (ROOT / rel).read_text(encoding="utf-8")


def read_json(rel):
    return json.loads(read_text(rel))


AUDIT = read_json("results/data_audit.json")
S2 = read_json("results/step2_summary.json")
S3 = read_json("results/step3_summary.json")
S4 = read_json("results/step4_summary.json")
S5 = read_json("results/step5_summary.json")
REPORT = read_text("results/validation_report.md")

RD, SM = "README.md", "SUMMARY.md"


def both(pattern, summary_pattern=None):
    """같은 수치가 두 문서에 적혀 있을 때. 문장이 다르면 정규식을 따로 줍니다."""
    return [(RD, pattern), (SM, summary_pattern or pattern)]


def only(doc, pattern):
    return [(doc, pattern)]


def extract(places):
    """문서에서 같은 자리를 뽑습니다. 여러 문서·여러 군데에 적혀 있으면 모두 같아야 합니다."""
    found = []
    for doc, pattern in places:
        hits = re.findall(pattern, read_text(doc))
        if not hits:
            raise LookupError(f"{doc} 에서 이 자리를 찾지 못했습니다: {pattern}")
        for h in hits:
            found.append("|".join(h) if isinstance(h, tuple) else h)
    uniq = sorted(set(found))
    if len(uniq) > 1:
        raise LookupError(f"같은 자리의 값이 문서 안에서 서로 다릅니다: {' / '.join(uniq)}")
    return uniq[0]


def metric(method, key="r_all"):
    return S4["median_metrics"][method][key]


def report_counts():
    """검증 보고서에서 PASS·FAIL 수를 셉니다. 표의 줄을 직접 세고 꼬리말과 맞춰 봅니다."""
    rows = re.findall(r"\| V\d+[a-z]? \| [^|]+ \| \*\*(PASS|FAIL)\*\* \|", REPORT)
    if not rows:
        raise LookupError("검증 보고서에서 기준 줄을 찾지 못했습니다")
    n_pass, n_fail = rows.count("PASS"), rows.count("FAIL")
    tail = re.search(r"PASS (\d+)개, FAIL (\d+)개", REPORT)
    if not tail:
        raise LookupError("검증 보고서 꼬리말을 찾지 못했습니다")
    if (int(tail.group(1)), int(tail.group(2))) != (n_pass, n_fail):
        raise LookupError(f"보고서 표({n_pass}/{n_fail})와 꼬리말({tail.group(1)}/{tail.group(2)})이 다릅니다")
    return n_pass, n_fail


def selftest_counts():
    """역방향 시험의 사례 수와 그중 잡혀야 하는 수를 소스에서 셉니다.

    실제로 돌려 읽지 않는 이유: 그 시험이 사례마다 저장소를 복사해 이 대조를 다시 돌리므로,
    여기서 실행하면 서로를 부르는 꼴이 됩니다.
    """
    text = read_text("check_doc_numbers_selftest.py")
    ids = re.findall(r'\("C\d\d"', text)
    declared_false = len(re.findall(r"\), False\),", text))
    if not ids:
        raise LookupError("역방향 시험에서 사례를 세지 못했습니다")
    return len(ids), len(ids) - declared_false


def retinoid_rank(query, drug):
    return S5["retinoid_ranks(1=가장 모방)"][query][drug]


# (항목, [(문서, 정규식)], 실제 값) — 실제 값은 문서에 적힌 표기까지 맞춘 문자열
CLAIMS = [
    ("덧셈 예측 r", both(r"덧셈 \*?\*?(?:A\+B )?r? ?\*?\*?(\d+\.\d+)", r"덧셈 A\+B r (\d+\.\d+)"),
     lambda: f"{metric('덧셈 A+B'):.3f}"),
    ("천장 r", both(r"천장 \*?\*?r (\d+\.\d+)", r"천장 r (\d+\.\d+)"), lambda: f"{metric('천장(다른 절반)'):.3f}"),
    ("기준선 r", both(r"기준선[^r]*r (\d+\.\d+)", r"평균 서명 r (\d+\.\d+)"), lambda: f"{metric('평균 서명'):.3f}"),
    ("전역 알파", both(r"전역 α (\d+\.\d+)"), lambda: f"{S4['alpha_global']:.3f}"),
    ("공통 반응 1회 덧셈", only(SM, r"기각\(r (\d+\.\d+)\)"), lambda: f"{metric('공통 반응 1회 덧셈 A+B−μ'):.3f}"),
    ("제외한 세포 수", both(r"이상값 ([\d,]+)개 제외", r"합쳐 ([\d,]+)개 제외"),
     lambda: f"{AUDIT['filter']['cells_removed']:,}"),
    ("guide 배정 불확실", only(SM, r"guide 배정 불확실 ([\d,]+)개"),
     lambda: f"{AUDIT['missing']['good_coverage_false']:,}"),
    ("필터 후 세포 수", only(SM, r"필터 후 세포 ([\d,]+)개"), lambda: f"{AUDIT['filter']['cells_kept']:,}"),
    ("단일 교란 종수", only(SM, r"단일 교란 ([\d,]+)종"),
     lambda: f"{AUDIT['bias']['n_perturbations']['single']:,}"),
    ("이중 교란 종수", only(SM, r"이중 교란 ([\d,]+)종"),
     lambda: f"{AUDIT['bias']['n_perturbations']['double']:,}"),
    ("대조군 세포 수", only(SM, r"대조군 ([\d,]+)개"), lambda: f"{AUDIT['bias']['n_control_cells']:,}"),
    ("유전자 수", only(SM, r"유전자 ([\d,]+)개\."), lambda: f"{AUDIT['genes']['kept']:,}"),
    ("교란당 세포 범위", only(SM, r"교란당 세포 ([\d,]+)~([\d,]+)개"),
     lambda: "{min:,}|{max:,}".format(**AUDIT["bias"]["cells_per_perturbation"])),
    ("교란당 세포 배수", only(SM, r"\((\d+)배 차이\)"),
     lambda: str(round(AUDIT["bias"]["cells_per_perturbation"]["max_over_min"]))),
    ("Cramér V", only(SM, r"Cramér V (\d+\.\d+)"),
     lambda: f"{AUDIT['bias']['perturbation_x_gemgroup_cramers_v']:.2f}"),
    ("켜진 표적 수", both(r"단일 표적 \*?\*?(\d+) / (\d+)", r"단일 표적 (\d+) / (\d+)"),
     lambda: f"{S2['single_targets_lfc_positive']}|{S2['single_targets_measured']}"),
    ("켜진 표적 비율", both(r"\((\d+\.\d)%\)"),
     lambda: f"{S2['single_targets_lfc_positive'] / S2['single_targets_measured'] * 100:.1f}"),
    ("split-half 재현성", both(r"재현성 중앙값 \*?\*?(\d+\.\d+)"),
     lambda: f"{S2['split_half_r_median_single']:.3f}"),
    ("공통 반응 제거 후 재현성", only(SM, r"재현성 (\d+\.\d+) 유지"),
     lambda: f"{S2['split_half_r_centered_median_single']:.3f}"),
    ("평균 상관 제거 전", both(r"평균 상관 \*?\*?(\d+\.\d+)"), lambda: f"{S3['mean_pairwise_corr_raw']:.3f}"),
    ("평균 상관 제거 후", both(r"평균 상관 \*?\*?[\d.]+ → (\d+\.\d+)"),
     lambda: f"{S3['mean_pairwise_corr_specific']:.3f}"),
    ("검증 PASS 수", both(r"PASS (\d+) / FAIL \d+", r"PASS (\d+)개"), lambda: str(report_counts()[0])),
    ("검증 FAIL 수", both(r"PASS \d+ / FAIL (\d+)", r"FAIL (\d+)개"), lambda: str(report_counts()[1])),
    ("원 질의의 서로 다른 약", only(SM, r"상위 10에 서로 다른 약 (\d+)개"),
     lambda: str(S5["specificity"]["[원]"]["n_distinct_drugs"])),
    ("고유 질의의 서로 다른 약", only(SM, r"\[고유\] 질의 (\d+)개"),
     lambda: str(S5["specificity"]["[고유]"]["n_distinct_drugs"])),
    ("양성 대조 순위", only(SM, r"tamibarotene (\d+)위, AM-580 (\d+)위"),
     lambda: f"{retinoid_rank('CEBPE [고유]', 'Tamibarotene')}|{retinoid_rank('CEBPE [고유]', 'AM-580')}"),
    ("약물 서명 수", only(SM, r"/ ([\d,]+)개"), lambda: f"{S5['n_drugs']:,}"),
    # 이 대조 자체를 설명하는 수치도 자리로 둡니다. 항목을 늘리고 문서를 안 고치면 어긋나므로.
    ("대조 자리 수", only(RD, r"대조 (\d+)자리"), lambda: str(len(CLAIMS) + len(UNCHECKABLE))),
    ("역방향 사례 수", only(RD, r"역방향 (\d+)가지"), lambda: str(selftest_counts()[0])),
    ("역방향 검출 수", only(RD, r"(\d+)가지 중 (\d+)가지가 잡히고"),
     lambda: "{}|{}".format(*selftest_counts())),
]

# 결과 파일에 출처가 없어 대조할 수 없는 자리. 통과로 세지 않습니다.
UNCHECKABLE = [
    ("원본 파일 크기", only(RD, r"약 (\d+)MB"),
     "내려받는 h5ad 크기는 결과 파일에 적히지 않습니다. 실제로 내려받아 봐야 압니다. "
     "무결성은 md5·sha256 으로 확인하므로 크기를 따로 적어 두지는 않았습니다."),
    ("실행 시간", only(RD, r"약 (\d+)~\d+분 걸립니다"),
     "실행 시간은 컴퓨터마다 다르고 결과 파일에 적히지 않습니다. 실제로 돌려 봐야 압니다."),
    ("메모리", only(RD, r"메모리 (\d+)GB"),
     "확인에 쓴 컴퓨터의 사양이고 결과 파일에 적히지 않습니다."),
]


def run():
    rows = []
    for name, places, actual in CLAIMS:
        try:
            written, real = extract(places), actual()
            rows.append((name, "통과" if written == real else "어긋남", f"문서 {written} / 실제 {real}"))
        except Exception as e:  # 자리를 못 찾은 것도 어긋남으로 셉니다(문장이 바뀐 것이므로)
            rows.append((name, "어긋남", str(e)))
    for name, places, reason in UNCHECKABLE:
        try:
            written = extract(places)
            if not (reason or "").strip():
                rows.append((name, "미선언", f"문서 {written} — 대조할 수 없는 근거가 적혀 있지 않습니다"))
            else:
                rows.append((name, "대조 불가", f"문서 {written} — {reason}"))
        except Exception as e:
            rows.append((name, "어긋남", str(e)))

    width = max(len(n) for n, _, _ in rows) + 2
    print("문서 수치 대조 (README.md, SUMMARY.md)")
    for name, mark, detail in rows:
        print(f"  {mark:<6} {name:<{width}} {detail}")
    bad = [r for r in rows if r[1] == "어긋남"]
    pend = [r for r in rows if r[1] == "대조 불가"]
    undecl = [r for r in rows if r[1] == "미선언"]
    print(f"\n{len(rows) - len(bad) - len(pend) - len(undecl)}/{len(rows)} 통과, "
          f"어긋남 {len(bad)}개, 대조 불가 {len(pend)}개(근거를 적어 선언한 자리)")
    if bad:
        print("문서와 실제가 어긋났습니다. 실제 값이 맞으면 문서를 고치고, 문서가 맞으면 결과 파일을 확인합니다. (종료 코드 1)")
        return 1
    if undecl:
        print("근거 없이 대조를 건너뛴 자리가 있습니다. 검사를 끝낸 것이 아닙니다. (종료 코드 2)")
        return 2
    return 0


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        from check_doc_numbers_selftest import main as selftest_main
        sys.exit(selftest_main())
    sys.exit(run())
