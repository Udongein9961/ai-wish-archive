import hashlib
import os
import sys
from pathlib import Path

for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','OMP_THREAD_LIMIT'):
    os.environ[var]='1'
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'geometry-scan'))
LOCK={
 'geometry-scan/gather.py':'ff1a5d892eb17715174b03d1ec727c83aae903952b44d2e341ed57386ca34e1a',
 'geometry-scan/scan.py':'d8133cb8127a3966a5a6f2c48685dd76f8039865fdfcef32b44c4322ce4cf536',
 'public-study/replay.py':'77dce70df181012511f5fff99413cdb6fdda5e43e3b2edaab9e9d09f4a3863eb',
 'public-study/routes.py':'e8726a8c82781c26d1e602b5a5472e10cce761259c1a434c96be5d286b80d1cc',
 'public-study/corpus.py':'ad46e1a5c081d63785720a6b087fd63e12bf3d348e9fcb91306080a047a41329'}


def check_lock():
    for name,h in LOCK.items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
