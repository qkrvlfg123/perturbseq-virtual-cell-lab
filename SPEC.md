# SPEC — Perturb-seq 교란 반응 분석 명세

작성일: 2026-11-22 (분석 실행 전에 작성했습니다. 실행 뒤 바뀐 점은 `DECISIONS.md`에 날짜와 함께 남깁니다)

## 1. 목표

K562 세포에서 유전자 하나 또는 둘을 CRISPRa로 켰을 때 전사체가 어떻게 바뀌는지를 다음 다섯 가지로 정리합니다.

1. CRISPRa의 표적 유전자 활성화 여부를 확인합니다
2. 교란별 발현 변화(서명)를 만들고 재현성을 잽니다
3. 비슷한 서명을 내는 유전자끼리 묶어 생물학적 프로그램을 찾습니다
4. 단일 교란 두 개만 보고 이중 교란 결과를 예측하고, 단순 기준선과 천장을 같이 잽니다
5. 유전자 교란 서명을 약물 서명(LINCS L1000)과 비교해 비슷하거나 반대인 약을 찾습니다

이 분석은 결과를 새로 주장하려는 것이 아니고, 이 분야의 질문과 방법을 직접 돌려 보며 이해하려는 학습용 재분석.

## 2. 데이터 출처

| 항목 | 값 |
|---|---|
| 원 논문 | Norman TM et al., *Exploring genetic interaction manifolds constructed from rich single-cell phenotypes*, Science 365:786 (2019) |
| 원 데이터 | GEO GSE133344 |
| 사용 파일 | scPerturb 정리본 `NormanWeissman2019_filtered.h5ad` |
| URL | https://zenodo.org/records/7041849/files/NormanWeissman2019_filtered.h5ad |
| 레코드 | Zenodo 10.5281/zenodo.7041849, 버전 1.0 (2022-08-22 공개) |
| 라이선스 | CC BY 4.0 |
| 다운로드 날짜 | 2026-11-22 |
| 크기 | 698,680,199 bytes |
| MD5 (Zenodo 공시값) | `c870e6967d91c017d9da827bab183cd6` |
| SHA256 (내려받은 파일) | `efde6f5301fe256725dce1d980f37bd96a13481a9a16135515897368e631affc` |

외부 유전자 집합(Enrichr 라이브러리)은 `step0_fetch.py`가 한 번 내려받아 `data/genesets/`에 저장하고, SHA256을 `locks/data_lock.json`에 기록합니다. 재실행할 때는 다시 내려받지 않고 저장된 파일을 해시로 확인한 뒤 씁니다.

| 라이브러리 | 용도 |
|---|---|
| `MSigDB_Hallmark_2020` | 3단계 경로 농축 |
| `GO_Biological_Process_2023` | 3단계 경로 농축 |
| `LINCS_L1000_Chem_Pert_Consensus_Sigs` | 5단계 약물 연결성(주 분석) |
| `LINCS_L1000_Chem_Pert_up` / `_down` | 5단계 민감도 분석(골수계 세포주만) |

## 3. 변수 정의

| 이름 | 정의 |
|---|---|
| 세포 | h5ad의 행 하나. 10x 바코드 하나 |
| 교란 라벨 | `obs["perturbation"]` 문자열. `control`, `KLF1`(단일), `CEBPE_RUNX1T1`(이중) 형식 |
| 표적 유전자 | 교란 라벨을 `_`로 나눈 유전자 이름. `control`은 표적이 없습니다 |
| 교란 종류 | 표적 0개 = control, 1개 = single, 2개 = double. `obs["nperts"]`와 일치해야 합니다 |
| 대조군 | 음성 대조 guide(NegCtrl)만 받은 세포. 라벨 `control` |
| 정규화 | 세포마다 총 UMI를 10,000으로 맞춘 뒤 `log(1+x)` (scanpy `normalize_total` + `log1p`) |
| pseudo-bulk | 같은 교란 라벨 세포들의 정규화 발현 평균 |
| LFC(서명, signature) | 교란 pseudo-bulk − 대조군 pseudo-bulk. log1p 공간의 차이라 자연로그 배수변화에 가깝다 |
| split-half LFC | 교란·대조군 세포를 무작위로 반씩 나눠(halfA/halfB) 각각 계산한 LFC |
| 재현성 r | halfA LFC와 halfB LFC의 Pearson 상관(반응 유전자 위) |
| 반응 유전자 | **단일 교란** LFC의 교란 간 분산 상위 1,000개 유전자. 이중 교란 정보는 쓰지 않습니다 |
| 서명 크기 | 반응 유전자 위 LFC 벡터의 L2 노름 |
| DE 유전자 수 | 대조군 대비 t-검정 BH 보정 p < 0.05 이고 \|log2FC\| > 0.5 인 유전자 수 |
| 덧셈 예측 | 이중 교란 (A,B)의 예측 = LFC_A + LFC_B |
| GI 계수 c1, c2 | 관찰 LFC_AB ≈ c1·LFC_A + c2·LFC_B 의 최소제곱 계수(절편 없음, 반응 유전자 위) |
| GI 지표 | c_sum = c1 + c2 (**2**보다 크면 시너지, 작으면 완충. 순수 덧셈은 c1 = c2 = 1), 선형 R² (낮으면 덧셈으로 설명 안 되는 새 효과), 우세도 = log2(\|c1\|/\|c2\|). *2026-11-23 수정: 처음에 기준을 1로 잘못 적었습니다. `DECISIONS.md` D10 참고* |
| 연결성 점수 CS | [(질의↑∩약↑)+(질의↓∩약↓)−(질의↑∩약↓)−(질의↓∩약↑)] / (질의 유전자 수). 질의는 상위 증가·감소 각 100개 |
| 연결성 z | 같은 크기 무작위 유전자 집합 1,000개로 만든 귀무분포 대비 z 점수 |

## 4. 규칙

### 세포 필터
- `good_coverage == False`(guide 검출 UMI가 부족해 교란 배정이 불확실한 세포)는 제외한다
- 세포당 총 UMI, 검출 유전자 수, 미토콘드리아 비율을 log 척도 중앙값 ± 5 MAD 밖이면 제외합니다(미토콘드리아는 위쪽만). 위쪽 극단 UMI는 doublet 의심으로 셉니다
- 라벨이 비었거나 `nperts`와 표적 개수가 다르면 제외한다

### 교란·유전자 필터
- 필터 후 세포가 30개 미만인 교란은 분석에서 제외한다
- 유전자는 전체 세포의 1% 이상에서 검출된 것만 남기되, 표적 유전자는 발현이 낮아도 남깁니다

### 누수 금지
- 반응 유전자는 단일 교란만으로 정합니다
- 이중 교란 (A,B)를 예측할 때 쓰는 정보는 단일 A, 단일 B 서명과 **(A,B)를 뺀 다른 쌍**에서 추정한 전역 계수뿐. (A,B) 자신의 세포는 예측에 쓰지 않습니다
- 예측 평가는 이중 교란 halfA에 대해 하고, 상위 20 유전자 선택은 halfB로 합니다(정답과 같은 세포로 평가 유전자를 고르지 않으려는 규칙)
- GI 계수 c1, c2는 관찰값에 직접 맞춘 서술 지표이고 예측 성능으로 보고하지 않습니다

### 재현성
- 난수 seed 0 고정(numpy `default_rng(0)`, scanpy·UMAP `random_state=0`)
- 스레드 수 고정: `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `NUMBA_NUM_THREADS` = 4, `PYTHONHASHSEED=0`
- 패키지 버전은 `requirements.txt`에 정확히 고정합니다
- 전체 실행은 `python run_all.py` 하나로 합니다

## 5. 검증 기준

`validate.py`가 아래를 assert로 확인하고 `results/validation_report.md`에 PASS/FAIL을 씁니다. 기준은 실행 전에 정한 값이고, 실패해도 기준을 바꾸지 않고 FAIL로 남긴 뒤 `DECISIONS.md`에 해석을 적습니다.

| ID | 항목 | 통과 조건 |
|---|---|---|
| V01 | 원본 파일 무결성 | MD5가 Zenodo 공시값, SHA256이 2절 값과 같습니다 |
| V02 | 유전자 집합 무결성 | `data/genesets/*.json` SHA256이 `locks/data_lock.json`과 같습니다 |
| V03 | 라벨 결측 | 필터 후 교란 라벨 결측 0개, 라벨·`nperts` 불일치 0개 |
| V04 | LFC 결측 | LFC 행렬 NaN 0개 |
| V05 | 대조군 크기 | 필터 후 대조군 세포 5,000개 이상 |
| V06 | 최소 세포 수 | 분석에 남은 모든 교란이 세포 30개 이상 |
| V07 | CRISPRa 작동 | 행렬에 있는 단일 표적 중 80% 이상이 LFC > 0 |
| V08 | 서명 재현성 | 단일 교란 split-half r 중앙값 0.3 이상 |
| V09 | 누수 규칙 | 반응 유전자가 단일 교란만으로 재계산한 목록과 같습니다. 각 쌍의 α가 그 쌍을 뺀 계산과 1e-12 안에서 같습니다 |
| V10 | 평가 설계 타당성 | 천장(다른 절반) 중앙값 r이 다른 모든 예측법보다 높습니다 |
| V11 | 재실행 일치 | 두 번 실행한 핵심 수치(요약 JSON의 숫자)가 상대오차 1e-6 안에서 같고, 약물 상위 10 목록이 같습니다 |
