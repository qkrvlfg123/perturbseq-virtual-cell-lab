# perturbseq-virtual-cell-lab

K562 세포에서 유전자 하나·둘을 CRISPRa로 켠 Perturb-seq 데이터(Norman et al., Science 2019)를 다시 분석했다.
교란 반응 서명을 만들고, 단일 교란으로 이중 교란을 예측해 보고, 약물 서명(LINCS L1000)과 연결했다.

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

Windows, Python 3.12, CPU만 쓴다. 메모리 16GB에서 확인했다.

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/Scripts/python.exe -r requirements-lock.txt   # 의존성까지 전부 고정한 목록(직접 쓰는 패키지만은 requirements.txt)
.venv/Scripts/python.exe run_all.py            # 한 번 실행 + 검증
.venv/Scripts/python.exe run_all.py --twice    # 두 번 실행해 재실행 일치까지 검증
.venv/Scripts/python.exe validate_selftest.py  # 검증 기준이 실제로 걸러내는지 역방향 시험
# 데이터를 프로젝트 밖에 둔 경우: PSV_DATA=<data 폴더> 를 앞에 붙여 실행함
```

- 원본 h5ad(약 700MB)는 `step0_fetch.py`가 Zenodo에서 받고 MD5·SHA256을 확인한다
- 유전자 집합(Enrichr)은 `data/genesets/`에 저장하고 해시를 `locks/data_lock.json`에 기록한다. 잠금 파일과 다른 파일이면 멈춘다
- 전체 1회 실행은 이 노트북(CPU 18스레드 중 4개 사용) 기준 약 15~20분 걸린다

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
figures/  results/  locks/
```

## 데이터 출처와 라이선스

- Norman TM, Horlbeck MA, Replogle JM, et al. Exploring genetic interaction manifolds constructed from rich single-cell phenotypes. *Science* 365, 786–793 (2019). GEO GSE133344
- scPerturb 정리본: Peidli S, Green TD, et al. *Nature Methods* (2024). Zenodo 10.5281/zenodo.7041849 (CC BY 4.0)
- 유전자 집합: Enrichr(MSigDB Hallmark 2020, GO BP 2023, LINCS L1000 Chem Pert)
