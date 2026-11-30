"""A balanced center has multiple saturated red neighbors of red block degree eight or nine."""
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'.sail-sat'))
from pysat.card import CardEnc,EncType
from pysat.formula import IDPool


def add(st,ds,matrix,formula,required):
    center=0 if ds[0]==(8,8) else 1;other=1-center
    assert st.n==33 and ds[center]==(8,8) and ds[other] in ((8,8),(9,9))
    assert (st.g[1][center]&st.g[1][other]).bit_count()==8
    blocks=[tuple(i for i in t if i!=center) for t,c in st.blocks.items() if c and center in t]
    assert len(blocks)==8 and sum(1<<v for pair in blocks for v in pair)==st.g[1][center]
    pool=IDPool(start_from=1+max(abs(v) for row in formula for v in row))
    nonempty=[]
    def bound(values,lo,hi,guard):
        if hi<0 or lo>len(values):formula.append(guard);return
        if lo>0:
            for row in CardEnc.atleast(lits=values,bound=lo,vpool=pool,encoding=EncType.seqcounter).clauses:
                formula.append([*guard,*row])
        if hi<len(values):
            for row in CardEnc.atmost(lits=values,bound=hi,vpool=pool,encoding=EncType.seqcounter).clauses:
                formula.append([*guard,*row])
    for h in sorted(v for t in blocks for v in t if v!=other):
        sel=pool.id();nonempty.append(sel)
        isred=st.g[1][h];isblue=st.g[0][h]
        unknown=[matrix[h][v] for v in range(33) if v!=h and not (isred|isblue)>>v&1]
        # Choose a degree-nine target as the specified edge whenever the star has one.
        high=16 if ds[other]==(8,8) else 18
        bound(unknown,16-isred.bit_count(),high-isred.bit_count(),[-sel])
        for pair in blocks:
            if h in pair or any(isred>>v&1 for v in pair):continue
            formula.append([-sel,*[matrix[h][v] for v in pair if not isblue>>v&1]])
    bound(nonempty,required-1,len(nonempty),[])
