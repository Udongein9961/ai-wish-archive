"""Replay each clause addition by unit propagation alone using the MiniSat backend."""
import gzip
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/".sail-sat"))
from pysat.formula import CNF
from pysat.solvers import Solver
def replay(path):
    cnf=CNF(from_file=str(path/"formula.cnf.gz"))
    with Solver(name="minisat22",bootstrap_with=cnf.clauses) as s, gzip.open(path/"proof.drat.gz","rt",encoding="ascii") as f:
        added=0
        empty=False
        for line in f:
            if line.startswith("d "):continue
            row=[int(v) for v in line.split()]
            assert row.pop()==0 and all(0<abs(v)<=cnf.nv for v in row)
            assert s.propagate(assumptions=[-v for v in row])[0] is False, (path,added)
            s.add_clause(row)
            empty=empty or not row
            added+=1
        assert empty
        print(path.name,added,"checked",flush=True)
        return added
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("paths",type=Path,nargs="*",help="certificate directories or directories containing them")
    p.add_argument("--expected",type=int)
    args=p.parse_args();paths=[]
    for root in args.paths or [HERE/"triangle-six-certificates"]:
        if (root/"formula.cnf.gz").is_file():paths.append(root)
        else:paths.extend(d for d in sorted(root.iterdir()) if d.is_dir() and (d/"formula.cnf.gz").is_file())
    assert paths and (args.expected is None or len(paths)==args.expected)
    print(len(paths),"archives",sum(replay(d) for d in paths),"checked additions",flush=True)
