# perturbseq-virtual-cell-lab

K562 세포에서 유전자 하나·둘을 CRISPRa로 켠 Perturb-seq 데이터(Norman et al., Science 2019)를 다시 분석했습니다.
교란 반응 서명을 만들고, 단일 교란으로 이중 교란을 예측해 보고, 약물 서명(LINCS L1000)과 연결했습니다.


**핵심 결과: 단일 교란 서명을 단순히 더하는 것만으로 이중 교란 반응을 r 0.910 까지 맞혔습니다. 같은 교란을 두 번 측정했을 때의 재현성(천장) r 0.941 과 거의 붙습니다.**

천장을 같이 낸 것이 요점입니다. 0.910 이 좋은 값인지는 천장 0.941 이 있어야 판단됩니다.
비교용 기준선(평균 서명)은 r 0.670 입니다.

| 단계 | 결과 |
|---|---|
| 데이터 점검 | 결측 0. guide 배정 불확실·이상값 7,013개 제외 |
| CRISPRa 작동 확인 | 단일 표적 **102 / 104 (98.1%)** 가 실제로 켜졌다 |
| 서명 신뢰도 | split-half 재현성 중앙값 **0.921** |
| 공통 반응 제거 | 빼지 않으면 군집이 안 보입니다 (평균 상관 **0.278 → 0.005**) |
| **이중 교란 예측** | 덧셈 **r 0.910** · 천장 **r 0.941** · 기준선 0.670 · 전역 α 0.803 |
| 약물 연결 | 중복 약물을 걷어내는 [고유] 질의로 바꿔 MEK 억제제 반복을 해소 |
| 검증 | 기준 **PASS 11 / FAIL 0**, 2회 실행 결과 일치 확인 |

- **공통 반응을 빼야 기능 구조가 드러납니다.** 빼기 전 평균 상관 0.278 에서는 모든 교란이 비슷해 보였고, 제거 후 0.005 에서 CEBP·SPI1(골수 분화), CDKN1A/B/C(G1 정지), PTPN1·DUSP(신호 억제) 군집이 분리됐습니다.
- **CRISPRa 가 실제로 작동했는지를 먼저 확인했습니다**(102/104). 이 확인 없이는 뒤의 모든 결과가 무엇의 반응인지 알 수 없습니다.
- 실행 전에 기준을 정하고([SPEC.md](SPEC.md)), 판단을 기록하고([DECISIONS.md](DECISIONS.md)), 두 번 실행해 결과가 같은지 확인했습니다.

## 문서

| 파일 | 내용 |
|---|---|
| [STORY.md](STORY.md) | 설계 이유·결과·해석·용어 풀이를 이야기 순서로 정리한 본문 |
| [SUMMARY.md](SUMMARY.md) | 한 장 요약 |
| [SPEC.md](SPEC.md) | 실행 전에 정한 목표·데이터 출처·변수 정의·규칙·검증 기준 |
| [DECISIONS.md](DECISIONS.md) | 판단 기록(날짜·근거·대안·선택 이유·영향) |
| [results/data_audit.json](results/data_audit.json) | 결측·이상값·편향 점검 수치 |
| [results/validation_report.md](results/validation_report.md) | 검증 기준 PASS/FAIL |

## 실행

Windows, Python 3.12, CPU만 씁니다. 메모리 16GB에서 확인했습니다.

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/Scripts/python.exe -r requirements-lock.txt   # 의존성까지 전부 고정한 목록(직접 쓰는 패키지만은 requirements.txt)
.venv/Scripts/python.exe run_all.py            # 한 번 실행 + 검증
.venv/Scripts/python.exe run_all.py --twice    # 두 번 실행해 재실행 일치까지 검증
.venv/Scripts/python.exe validate_selftest.py  # 검증 기준이 실제로 걸러내는지 역방향 시험
# 데이터를 프로젝트 밖에 둔 경우: PSV_DATA=<data 폴더> 를 앞에 붙여 실행함
```

- 원본 h5ad(약 700MB)는 `step0_fetch.py`가 Zenodo에서 받고 MD5·SHA256을 확인합니다
- 유전자 집합(Enrichr)은 `data/genesets/`에 저장하고 해시를 `locks/data_lock.json`에 기록합니다. 잠금 파일과 다른 파일이면 멈춥니다
- 전체 1회 실행은 이 노트북(CPU 18스레드 중 4개 사용) 기준 약 15~20분 걸립니다

## 구성

```
scripts/
  common.py                  경로·스레드 고정·그림 설정
  step0_fetch.py             다운로드와 해시 확인
  step1_audit_qc.py          결측·이상값·편향 점검, 세포 필터, 정규화
  step2_pseudobulk.py        표적 유전자 확인, pseudo-bulk LFC, split-half 재현성, DE
  step3_landscape.py         교란 서명 군집, 경로 농축, 분화 표지
  step4_double_prediction.py 이중 교란 예측(기준선·천장), 유전 상호작용
  step5_drug_connectivity.py LINCS 약물 서명 연결성
run_all.py                   전체 실행 + 스냅샷
validate.py                  SPEC 검증 기준 확인 (`--only V05` 로 하나만 판정 가능)
validate_selftest.py         검증 기준을 일부러 어긋나게 해 FAIL 이 나오는지 확인
check_doc_numbers.py         문서에 적은 숫자를 결과 파일과 대조 (대조 33자리)
figures/  results/  locks/
```

## 문서 수치 대조

이 README 와 `SUMMARY.md` 의 숫자는 `results/*.json` 과 `results/validation_report.md` 의 값을 글로 옮겨 적은 것입니다. 분석을 다시 돌리고 문서를 그대로 두면 두 곳이 어긋난 채 남습니다.

```bash
.venv\Scripts\python.exe check_doc_numbers.py              # 33자리 대조
.venv\Scripts\python.exe check_doc_numbers.py --selftest   # 역방향 28가지
```

- 대조는 "그 숫자가 문서 어딘가에 있는지"가 아니라 **같은 자리를 뽑아** 실제 값과 견주는 방식입니다. 한 수치가 두 문서에 적혀 있으면 둘 다 뽑아 서로 같은지도 봅니다. 예측값 r 0.910 처럼 머리글과 표에 같이 적힌 수치가 한쪽만 고쳐지는 것을 잡습니다.
- 검증 보고서는 PASS·FAIL 줄을 직접 세고 꼬리말("PASS 11개, FAIL 0개")과 맞춰 봅니다. 표에서 한 줄이 사라지면 꼬리말과 어긋나 걸립니다.
- 결과 파일에 출처가 없어 대조할 수 없는 자리 3개(원본 파일 크기, 실행 시간, 메모리)는 근거를 적어 선언하고 통과로 세지 않습니다. 모두 **돌려 봐야 아는 값**이라 결과 파일에 적히지 않습니다.
- 역방향 시험은 저장소를 임시 폴더에 복사해 한 군데씩 틀리게 바꾸고 **대조가 실패하는지** 확인합니다. 28가지 중 26가지가 잡히고, 잡히지 않는 2가지는 위에서 선언한 대조 불가 자리입니다. 이 시험으로 처음 쓴 소수 정규식 열세 개가 문장 끝 마침표까지 집는 것을 찾았습니다.

## 데이터 출처와 라이선스

- Norman TM, Horlbeck MA, Replogle JM, et al. Exploring genetic interaction manifolds constructed from rich single-cell phenotypes. *Science* 365, 786–793 (2019). GEO GSE133344
- scPerturb 정리본: Peidli S, Green TD, et al. *Nature Methods* (2024). Zenodo 10.5281/zenodo.7041849 (CC BY 4.0)
- 유전자 집합: Enrichr(MSigDB Hallmark 2020, GO BP 2023, LINCS L1000 Chem Pert)
