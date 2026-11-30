"""Project the four-clique common-neighbor bound inside completely exposed color neighborhoods."""
from itertools import combinations
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/".sail-sat"))
from pysat.card import CardEnc,EncType


def add_triangle_bounds(state,bounds,roots,edges,pool,formula,minimum_known=1):
    n=state.n;t=(n-1)//2;active=0
    assert n in (31,33)
    for i in roots:
        red,hi=bounds[i]
        assert red==hi and (state.g[0][i]|state.g[1][i]).bit_count()==n-1
        for c in (0,1):
            g=red if c else t-red;sign=1 if c else -1
            side=[u for u in range(n) if state.g[c][i]>>u&1]
            for tri in combinations(side,3):
                internal=list(combinations(tri,2))
                if any(state.g[1-c][a]>>b&1 for a,b in internal):continue
                guard=[-sign*edges[a][b] for a,b in internal if not state.g[c][a]>>b&1]
                if len(guard)>3-minimum_known:continue
                cap=1 if g==(10 if n==33 else 9) else 2
                undecided=[]
                for x in side:
                    if x in tri or any(state.g[1-c][x]>>y&1 for y in tri):continue
                    rays=[sign*edges[x][y] for y in tri if not state.g[c][x]>>y&1]
                    if rays:undecided.append(rays)
                    else:cap-=1
                if cap>=len(undecided):continue
                active+=1
                if cap<0:formula.append(guard);continue
                if cap==0:
                    formula.extend([*guard,*(-v for v in rays)] for rays in undecided);continue
                terms=[]
                for rays in undecided:
                    if len(rays)==1:terms.append(rays[0]);continue
                    v=pool.id();formula.append([v,*(-l for l in rays)]);terms.append(v)
                formula.extend([*guard,*cl] for cl in CardEnc.atmost(terms,bound=cap,vpool=pool,encoding=EncType.seqcounter).clauses)
    return active
