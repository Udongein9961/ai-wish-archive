"""Recount all eight-deletion neighborhoods directly, without quotienting by graph isomorphism."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json

HERE=Path(__file__).parent


def inside(mask,deleted,x,y):
    i,j=x//2,y//2
    if i==j:return True
    if (x,y) in deleted:return False
    bit=(i-1)*(14-i)//2+j-i-1 if i else None
    switch=0 if bit is None else (mask>>bit)&1
    return (x%2)^(y%2)==switch


if __name__=="__main__":
    counts=Counter();raw=0
    for d in range(8,17):
        table=json.loads((HERE/f"center-masks13-{d}.json").read_text());seen=set()
        for m,row in table.items():
            assert row["complete"]
            for pairs in row["deletions"]:
                deleted=frozenset(map(tuple,pairs));key=int(m),deleted
                assert len(deleted)==d and key not in seen
                seen.add(key)
                assert all(inside(int(m),(),i,j) and i//2!=j//2 for i,j in deleted)
                total=sum(all(inside(int(m),deleted,i,j) for i,j in combinations(q,2))
                          for q in combinations(range(16),4))
                counts[d,total]+=1;raw+=1
    assert counts=={(8,6):36}
    assert (33*6)%5==3
    print(raw,"labeled representatives with deficit at least eight; every one has six four-cliques")
    print("incidence total",33*6,"has residue",(33*6)%5,"modulo five")
