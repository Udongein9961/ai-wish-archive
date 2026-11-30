"""Search both the design and its coloring with one specified cyclic automorphism."""
from itertools import combinations
from pathlib import Path
import argparse
import gzip
import json
import sys

for directory in (".sail-deps",".sail-sat"):
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/directory))
from pysat.formula import IDPool
from pysat.solvers import Solver
from pysat.card import CardEnc,EncType


def search(n,k,fixed,budget,pattern=None,mask=None,solver="cadical195",matching=None,
           reflection=None,permutations=None,nine_anchor=False,certificate=None,four_layers=None,
           cyclic_four=False,center_colors=None,plane_mask=None,fixed_lines=None,square_sort=False,
           extra_clauses=None, compile_only=False):
    assert (n-fixed)%k==0
    moving=n-fixed
    def shift(x):
        return x if x>=moving else x//k*k+(x+1)%k
    def orbit(points):
        if permutations is not None:
            return sorted({tuple(sorted(perm[x] for x in points)) for perm in permutations})
        group=[]
        b=points
        while b not in group:
            group.append(b)
            b=tuple(sorted(shift(x) for x in b))
        return group
    pointset=range(n)
    pool=IDPool()
    edges={}
    for p in combinations(pointset,2):
        if p not in edges:
            var=pool.id()
            edges.update(dict.fromkeys(orbit(p),var))
    def edge(x,y):
        return edges[tuple(sorted((x,y)))]
    blocks={}
    rows={e:[] for e in edges.values()}
    done=set()
    clauses=set()
    def clause(lits):
        lits=set(lits)
        if not any(-v in lits for v in lits):
            clauses.add(tuple(sorted(lits)))
    for t in combinations(pointset,3):
        if t in done:
            continue
        orb=orbit(t)
        done.update(orb)
        pairs=[p for u in orb for p in combinations(u,2)]
        if len(pairs)!=len(set(pairs)):
            continue
        var=pool.id()
        blocks[var]=orb
        for e in {edges[p] for p in pairs}:
            rows[e].append(var)
        x,y,z=t
        e=edge(x,y)
        for h in (edge(x,z),edge(y,z)):
            clause([-var,-e,h]); clause([-var,e,-h])
        for p in pointset:
            if p not in t:
                signature=[e,edge(p,x),edge(p,y),edge(p,z)]
                clause([-var,*signature]); clause([-var,*(-v for v in signature)])
    for row in rows.values():
        clause(row)
        for i,j in combinations(row,2):
            clause([-i,-j])
    if four_layers is not None:
        regular,small=four_layers
        assert regular>0 and permutations is not None
        if fixed_lines is not None:
            lookup={t:j for j,orb in blocks.items() for t in orb}
            for t,c in fixed_lines:
                clause([lookup[t]])
                clause([edge(t[0],t[1]) if c else -edge(t[0],t[1])])
        elif plane_mask is not None:
            from runpy import run_path
            plane=run_path(str(Path(__file__).with_name("nine-extension.py")))
            lookup={t:j for j,orb in blocks.items() for t in orb}
            for i,line in enumerate(plane["LINES"]):
                x,y,z=(v+n-fixed for v in line)
                clause([lookup[x,y,z]])
                clause([edge(x,y) if (plane_mask>>i)&1 else -edge(x,y)])
        elif center_colors is None:
            clause([edge(n-fixed,n-fixed+1) if fixed>=3 else edge(0,1)])
        if center_colors is not None:
            assert fixed==1 and sum(small)==0
            for i in range(regular):
                clause([edge(4*i,n-1) if i<center_colors else -edge(4*i,n-1)])
        if square_sort:
            assert fixed==1 and small==(1,) and fixed_lines is not None
            short=4*regular
            options=[]
            # Orient every four-cycle by its signature on the fixed three-point subsystem.
            for j in range(regular):
                x=4*j
                a,b,o=edge(x,short),edge(x,short+1),edge(x,n-1)
                clause([a,-b])
                def deny(mask):
                    return [-v if mask>>i&1 else v for i,v in enumerate((a,b,o))]
                masks=(0,1,3,4,5)
                current={m:deny(m) for m in masks}
                if j:
                    for u in masks:
                        for v in masks:
                            if u>v:
                                clause(options[-1][u]+current[v])
                options.append(current)
            assert short==n-3
        start=4
        for size,count in [(4,regular-1),*((2,b) for b in small)]:
            masks=[m for m in range(1<<size)
                   if m==max(sum(((m>>((j+i)%size if cyclic_four else j^i))&1)<<j
                                 for j in range(size)) for i in range(size))]
            def forbid(offset,m):
                return [(-1 if (m>>j)&1 else 1)*edge(0,offset+j) for j in range(size)]
            for layer in range(count):
                if square_sort or (fixed_lines is not None and size==2):
                    break
                offset=start+size*layer
                for m in range(1<<size):
                    if m not in masks:
                        clause(forbid(offset,m))
                if layer and (center_colors is None or offset!=4*center_colors):
                    for m in masks:
                        for t in masks:
                            if m>t:
                                clause(forbid(offset-size,m)+forbid(offset,t))
            start+=size*count
        assert start==n-fixed
    elif nine_anchor:
        assert n==33 and permutations is not None
        lookup={t:j for j,orb in blocks.items() for t in orb}
        clause([lookup[0,27,30]])
        clause([edge(27,30)])
        for x in (9,18):
            for short in (27,30):
                for offset in (0,1):
                    clause([edge(x,short+offset),-edge(x,short+offset+1)])
        for short in (27,30):
            clause([edge(0,short+1),-edge(0,short+2)])
    elif reflection is not None:
        assert k==2 and fixed==1
        layers=moving//2
        lookup={t:j for j,orb in blocks.items() for t in orb}
        for a in range(layers):
            clause([lookup[2*a,2*a+1,moving]])
            lit=edge(2*a,moving)
            clause([lit if a<reflection else -lit])
            if a:
                # Flip each pair at will to put its red entry first relative to 0.
                clause([edge(0,2*a),-edge(0,2*a+1)])
                if a>=2 and a!=reflection:
                    # Sort the three patterns 00,10,11 within each star color.
                    for offset in (0,1):
                        clause([-edge(0,2*a-2+offset),edge(0,2*a+offset)])
    elif matching is not None:
        assert fixed in (1,3) and k%2 and (n-fixed)%(2*k)==0
        layers=(n-fixed)//k
        isolated=moving
        lookup={t:j for j,orb in blocks.items() for t in orb}
        if fixed==3:
            clause([edge(isolated,isolated+1)])
        for a in range(0,layers,2):
            clause([lookup[a*k,(a+1)*k,isolated]])
        if fixed==1:
            # Exchange colors and permute the paired layers at the fixed point.
            red_pairs=int(matching)
            for a in range(layers):
                e=edge(a*k,isolated)
                clause([e if a//2<red_pairs else -e])
        # Two invariant matchings give even alternating cycles on the layers,
        # with a shared layer-pair counted as a cycle of half-length one.
        cycle_lengths=[int(z) for z in matching] if fixed==3 else []
        assert fixed==1 or sum(cycle_lengths)==layers//2
        start=0
        for length in cycle_lengths:
            for i in range(length):
                a=start+2*i+1
                b=start+(2*i+2)%(2*length)
                if i<length-1:
                    v=tuple(sorted((a*k,b*k,isolated+1)))
                    clause([lookup[v]])
                else:
                    clause([lookup[tuple(sorted((a*k,b*k+d,isolated+1)))] for d in range(k)])
            start+=2*length
    elif pattern is None:
        if extra_clauses is None:
            clause([edge(0,1)])
    else:
        assert (n,k,fixed)==(33,11,0)
        # Independent shifts in the three point orbits normalize an ABC block.
        abc=next(j for j,orb in blocks.items() if (0,11,22) in orb)
        clause([abc])
        for layer,degree in enumerate(pattern):
            root=k*layer
            incident=[edge(root,p) for p in pointset if p!=root]
            # A repeated variable here represents two neighbors in the same layer.
            card=CardEnc.equals(incident,bound=2*degree,vpool=pool,encoding=EncType.seqcounter)
            for r in card.clauses:
                clause(r)
        if mask is not None:
            for d in range(1,6):
                clause([edge(0,d) if mask>>(d-1)&1 else -edge(0,d)])
    if extra_clauses is not None:
        extra_clauses(edge,{t:j for j,orb in blocks.items() for t in orb},clause,pool)
    ordered=sorted(clauses)
    if compile_only:
        return [list(row) for row in ordered]
    if certificate is not None:
        certificate=Path(certificate)
        certificate.mkdir(parents=True,exist_ok=False)
        with gzip.open(certificate/"formula.cnf.gz","wt",encoding="ascii",newline="\n") as out:
            out.write(f"p cnf {pool.top} {len(ordered)}\n")
            for row in ordered:
                out.write(" ".join(map(str,(*row,0)))+"\n")
    with Solver(name=solver,bootstrap_with=ordered) as sat:
        sat.conf_budget(budget)
        answer=sat.solve_limited()
        print(n,k,fixed,pattern,mask,"orbits",len(blocks),"clauses",len(clauses),
              {True:"SAT",False:"UNSAT",None:"UNKNOWN"}[answer],sat.accum_stats(),flush=True)
        if certificate is not None and answer is False:
            # Trace only an UNSAT run. A SAT certificate is the assignment.
            with Solver(name=solver,with_proof=True) as logger:
                logger.append_formula(ordered)
                logger.conf_budget(budget)
                if logger.solve_limited() is not False:
                    raise ValueError("proof-producing run failed to certify UNSAT")
                proof=logger.get_proof()
            if not proof or "0" not in proof:
                raise ValueError("solver did not return an empty-clause proof")
            with gzip.open(certificate/"proof.drat.gz","wt",encoding="ascii",newline="\n") as out:
                for step in proof:
                    out.write(step+"\n")
        if answer:
            model=set(sat.get_model())
            selected={t:(edge(t[0],t[1]) in model) for j,orb in blocks.items() if j in model
                      for t in orb}
            colors={}
            for t,c in selected.items():
                for p in combinations(t,2):
                    assert p not in colors
                    colors[p]=c
            assert len(colors)==n*(n-1)//2
            for t,c in selected.items():
                assert all(p in t or any(colors[tuple(sorted((p,x)))]!=c for x in t)
                           for p in pointset)
            print(sorted(selected.items()),flush=True)
            if certificate is not None:
                (certificate/"model.json").write_text(json.dumps(sorted(model))+"\n")
                (certificate/"blocks.json").write_text(json.dumps(sorted(selected.items()))+"\n")
        return answer


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("n","cycle","fixed","budget"):
        parser.add_argument(key,type=int)
    parser.add_argument("--layers",choices=["free","balanced","mixed"])
    parser.add_argument("--mask",type=int)
    parser.add_argument("--solver",default="cadical195")
    parser.add_argument("--matching")
    parser.add_argument("--reflection",type=int)
    parser.add_argument("--certificate",type=Path,help="write CNF and proof or model to a fresh directory")
    args=parser.parse_args()
    pattern={None:None,"free":(),"balanced":(8,8,8),"mixed":(9,8,7)}[args.layers]
    search(args.n,args.cycle,args.fixed,args.budget,pattern,args.mask,args.solver,args.matching,
           args.reflection,certificate=args.certificate)
