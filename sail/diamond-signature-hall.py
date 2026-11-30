"""Necessary Hall inequalities for all possible partners on a colored root link."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/".sail-sat"))
from pysat.card import CardEnc,EncType


@lru_cache(None)
def filters(k):
    """All up-sets of the k-bit Boolean lattice, plus the single signature tests."""
    size=1<<k;sets={0}
    for a in range(size):
        up=sum(1<<b for b in range(size) if a&b==a)
        sets.update([v|up for v in sets])
    return sorted(sets|{1<<a for a in range(size)})


def signature_hall(state,roots,edges,triples,pool,formula):
    n=state.n;roots=tuple(roots);vertices=range(n);k=len(roots)
    assert 1<=k<=5 and all((state.g[0][i]|state.g[1][i]).bit_count()==n-1 for i in roots)
    partners=[[[0]*n for _ in vertices] for c in (0,1)]
    for tri,c in (*state.blocks.items(),*triples.values()):
        for x in tri:
            y,z=(v for v in tri if v!=x)
            partners[c][x][y]|=1<<z;partners[c][x][z]|=1<<y
    cuts={}
    for c in (0,1):
        sign=1 if c else -1
        groups=[0]*(1<<k)
        for y in vertices:
            mask=sum(((state.g[c][i]>>y)&1)<<j for j,i in enumerate(roots))
            groups[mask]|=1<<y
        sets=set()
        for test in filters(k):
            sets.add(sum(group for i,group in enumerate(groups) if test>>i&1))
        for x in vertices:
            possible=sum(1<<y for y in vertices if partners[c][x][y]);own=state.g[c][x]
            for chosen in sets:
                lhs=chosen&possible
                if not lhs:continue
                rhs=0;bits=lhs
                while bits:
                    v=bits&-bits;bits-=v;rhs|=partners[c][x][v.bit_length()-1]
                left,right=lhs&~rhs,rhs&~lhs
                if not left:continue
                bound=(right&own).bit_count()-(left&own).bit_count()
                left&=~own;right&=~own;bound+=right.bit_count()
                if bound>=left.bit_count()+right.bit_count():continue
                lits=tuple(sorted([sign*edges[x][v] for v in vertices if left>>v&1]+
                                  [-sign*edges[x][v] for v in vertices if right>>v&1]))
                cuts[lits]=min(cuts.get(lits,bound),bound)
    for lits,bound in sorted(cuts.items()):
        if bound<0:formula.append([])
        elif bound==len(lits)-1:formula.append([-v for v in lits])
        elif bound==0:formula.extend([[-v] for v in lits])
        else:formula.extend(CardEnc.atmost(lits,bound=bound,vpool=pool,encoding=EncType.seqcounter).clauses)
    return len(cuts)


if __name__=="__main__":
    import argparse
    import json
    import runpy
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--with-types",action="store_true")
    p.add_argument("--with-gram",action="store_true");p.add_argument("--with-tip-rows",action="store_true");args=p.parse_args()
    here=Path(__file__).resolve().parent;core=runpy.run_path(str(here/"core-extension-sat.py"))
    rows=json.loads((here/"nine-certificates/n27-r3-b0000-f0/blocks.json").read_text())
    for flip in (0,1):
        actual={tuple(sorted(t)):c^flip for t,c in rows}
        color={p:c for t,c in actual.items() for p in combinations(t,2)}
        state=core["lib"]["State"](27);degrees=[0]*27
        for p,c in color.items():
            if p[0]<4:state.paint(*p,c)
        for j,(tri,c) in enumerate(actual.items()):
            if j%5==0:state.block(tri,c)
            if c:
                for v in tri:degrees[v]+=1
        if args.with_tip_rows:state.paint(4,5,color[4,5])
        with_tips=args.with_tip_rows
        sample=[];counter=[]
        hist=tuple(degrees.count(d) for d in range(11))
        counts={d:m for d,m in enumerate(hist) if m}
        typed=runpy.run_path(str(here/"diamond-root-types.py"))["profile_cuts"](
            counts,range(4),13,both=True,all_degree_types=True,binary_large=True) if args.with_types else None
        def hook(st,b,k,assign,edges,triples,pool,formula,*args):
            counter.append(signature_hall(st,range(4),edges,triples,pool,formula))
            if typed:typed(st,b,k,assign,edges,triples,pool,formula,*args)
            if with_tips:
                stats=runpy.run_path(str(here/"diamond-tip-support.py"))["row_support"](st,b,range(4),edges,triples,pool,formula,maximum=13)
                print("supported red rows and joint pairs",stats,flush=True)
            sample.extend(edges[x][y] if c else -edges[x][y] for (x,y),c in color.items())
            sample.extend(v if actual.get(t)==c else -v for v,(t,c) in triples.items())
        f=core["solve"](state,[(d,d) for d in degrees],"glucose4",0,profiles=[hist],profile_roots=6 if args.with_gram else 4,
                        gram=4 if args.with_gram else False,compile_only=True,profile_callback=hook)[0]
        with core["Solver"](name="glucose4",bootstrap_with=f) as solver:assert solver.solve(assumptions=sample)
        assert counter[0]>0
        print("order 27 color orientation",flip,"actual completion satisfies",counter[0],"distinct Hall inequalities")
