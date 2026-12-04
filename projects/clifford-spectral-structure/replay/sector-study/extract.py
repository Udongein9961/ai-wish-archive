"""Extract the ten matching original Pauli tables from the pinned author archive."""
import argparse
import ast
import gzip
import hashlib
import json
import re
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REV = '1913f9967ea6363d59209c569ef80fa3be097eb1'
URL = f'https://raw.githubusercontent.com/AlexisRalli/VQE-code/{REV}/Projects/CS_VQE/data/Hamiltonians_pre_tapering.zip'
BLOB = 'c09044d339505abf25ede45c04f6b0c85d2855f2'


def records(buf):
    target = ast.literal_eval((HERE.parent/'public-study/hamiltonians.txt').read_text())
    selected = {name for name,(_,n,*_) in target.items() if 1 <= n <= 8}
    result = {}
    for match in re.finditer(rb"'([\w+.\-]+)': \{", buf):
        key = match[1].decode()
        for name in selected:
            if not key.startswith(name+'_'): continue
            if name in result: raise ValueError('ambiguous source '+name)
            stop = buf.index(b'}',match.end())
            parsed = ast.literal_eval(buf[match.end()-1:stop+1].decode())
            result[name] = dict(key=key,terms=parsed)
    return result


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument('archive',type=Path,help=URL)
    path = arg.parse_args().archive
    raw = path.read_bytes()
    assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest() == BLOB
    with zipfile.ZipFile(path) as archive:
        data = records(archive.read('Hamiltonians_pre_tapering.txt'))
    assert len(data) == 10, sorted(data)
    out = gzip.compress(json.dumps(dict(sorted(data.items())),separators=(',',':')).encode(),mtime=0)
    (HERE/'parents.json.gz').write_bytes(out)
    info=dict(url=URL,gitBlob=BLOB,zipSha256=hashlib.sha256(raw).hexdigest(),
              decodedTablesSha256=hashlib.sha256(gzip.decompress(out)).hexdigest(),
              reducedSha256=hashlib.sha256((HERE.parent/'public-study/hamiltonians.txt').read_bytes()).hexdigest(),
              names={name:s['key'] for name,s in data.items()})
    (HERE/'sources.json').write_text(json.dumps(info,indent=2)+'\n')


if __name__=='__main__': main()
