"""0단계: 데이터를 내려받고 해시로 확인함.

- 원본 h5ad가 없으면 Zenodo에서 받음. 있으면 다시 받지 않음
- MD5(Zenodo 공시값)와 SHA256(SPEC.md 기록값)을 확인하고 다르면 멈춤
- Enrichr 유전자 집합은 처음 한 번만 받아 data/genesets/에 저장하고, SHA256을 locks/data_lock.json에 기록함
  재실행할 때는 저장 파일을 쓰고 해시만 확인함(서버 쪽 라이브러리가 바뀌어도 결과가 흔들리지 않게 하려는 장치임)
"""
import hashlib
import json
import sys
import urllib.request
from datetime import date

from common import GENESETS, LOCKS, RAW_H5AD, sha256

URL = "https://zenodo.org/records/7041849/files/NormanWeissman2019_filtered.h5ad?download=1"
MD5 = "c870e6967d91c017d9da827bab183cd6"
SHA256 = "efde6f5301fe256725dce1d980f37bd96a13481a9a16135515897368e631affc"
LIBS = ["MSigDB_Hallmark_2020", "GO_Biological_Process_2023", "LINCS_L1000_Chem_Pert_Consensus_Sigs",
        "LINCS_L1000_Chem_Pert_up", "LINCS_L1000_Chem_Pert_down"]

RAW_H5AD.parent.mkdir(exist_ok=True)
GENESETS.mkdir(parents=True, exist_ok=True)
LOCKS.mkdir(exist_ok=True)

if not RAW_H5AD.exists():
    print("원본 내려받는 중(약 700MB)")
    urllib.request.urlretrieve(URL, RAW_H5AD)

md5 = hashlib.md5()
with open(RAW_H5AD, "rb") as f:
    for chunk in iter(lambda: f.read(1 << 20), b""):
        md5.update(chunk)
got_sha = sha256(RAW_H5AD)
if md5.hexdigest() != MD5 or got_sha != SHA256:
    sys.exit(f"원본 해시 불일치: md5={md5.hexdigest()} sha256={got_sha}")
print("원본 해시 확인 완료")

lock_path = LOCKS / "data_lock.json"
lock = json.load(open(lock_path, encoding="utf-8")) if lock_path.exists() else {
    "created": str(date.today()),
    "raw": {"file": RAW_H5AD.name, "url": URL, "md5": MD5, "sha256": SHA256},
    "genesets": {},
}

for lib in LIBS:
    path = GENESETS / f"{lib}.json"
    if not path.exists():
        import gseapy as gp

        print(f"{lib} 내려받는 중")
        json.dump(gp.get_library(lib), open(path, "w", encoding="utf-8"))
    h = sha256(path)
    if lib in lock["genesets"]:
        if lock["genesets"][lib]["sha256"] != h:
            sys.exit(f"{lib} 해시가 잠금 파일과 다름. 같은 파일로 재현하려면 원래 파일을 복구해야 함")
    else:
        lock["genesets"][lib] = {"file": path.name, "sha256": h, "source": "Enrichr via gseapy.get_library",
                                 "fetched": str(date.today())}
json.dump(lock, open(lock_path, "w", encoding="utf-8"), ensure_ascii=False, indent=2)
print("유전자 집합 해시 확인 완료")
