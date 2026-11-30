"""RUP-certify that the projected 16-point graphs cover every balanced near side at maximum 13."""
from pathlib import Path
import argparse,gzip,json,runpy

HERE=Path(__file__).parent
local=runpy.run_path(str(HERE/"neighborhood-packing.py"))
proof=runpy.run_path(str(HERE/"six-clique-proofbook.py"))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path);p.add_argument("--slice",nargs=2,type=int,default=(0,1))
    p.add_argument("--range",nargs=2,type=int,default=(0,8),metavar=("MIN","MAX"))
    p.add_argument("--packing-cuts",action="store_true")
    p.add_argument("--whole-paired",type=Path,help="certify all graphs with profit at least eight, without any degree-balance assumptions")
    p.add_argument("--pairs",type=int,choices=(7,8),default=8)
    p.add_argument("--profit",type=int,default=8)
    p.add_argument("--near31-low",type=int,choices=(7,8))
    p.add_argument("--tight-profit",action="store_true")
    p.add_argument("--replay",action="store_true");a=p.parse_args()
    low,high=a.range
    s=a.pairs
    assert 0<=low<=high<=(s*(s-1) if a.whole_paired else 16)
    assert a.whole_paired or s==8 and a.profit==8 and a.near31_low is None
    maxima=json.loads((HERE/"neighborhood-zero-blocks.json").read_text())[str(s)]
    masks=sorted(int(m) for m,k in maxima.items() if k>=a.profit)
    records={m:[] for m in masks}
    tables=[a.whole_paired] if a.whole_paired else [HERE/f"center-masks13-{d}.json" for d in range(low,high+1)]
    for path in tables:
        table=json.loads(path.read_text())
        for m,row in table.items():
            assert row["complete"]
            if int(m) not in records:
                assert not row["deletions"]
                continue
            records[int(m)].extend(x for x in row["deletions"] if low<=len(x)<=high)
    adds=0;cases=0
    with gzip.open(a.output,"rt" if a.replay else "xt",encoding="ascii") as f:
        for i,m in enumerate(masks):
            if i%a.slice[1]!=a.slice[0]:continue
            line=json.loads(next(f)) if a.replay else None
            def check(formula,variables):
                for row in records[m]:
                    deleted=set(map(tuple,row))
                    assert deleted<=variables.keys()
                    formula.append([-v if pair in deleted else v for pair,v in variables.items()])
                if line is None:
                    _,lines=proof["generate"](formula)
                    print(json.dumps([m,lines],separators=(",",":")),file=f,flush=True)
                else:
                    assert line[0]==m
                    lines=line[1];proof["check"](formula,lines)
                return len(lines)
            adds+=local["threshold"](s,m,13,high,a.profit+low if a.packing_cuts else a.profit,a.profit,balanced_vertex=not a.whole_paired,
                consume=check,minimum_deficit=low,zero_cap=maxima[str(m)] if a.packing_cuts else None,
                root_triangles=bool(a.whole_paired),near31_low=a.near31_low,tight_profit=a.tight_profit)
            cases+=1
        if a.replay:assert not f.readline()
    print(cases,"signature classes",adds,"verified RUP additions",flush=True)
