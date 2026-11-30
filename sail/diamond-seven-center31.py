"""Choose an order-31 native seven-block side with a limited number of missing matching edges."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parent
sides=runpy.run_path(str(HERE/"two-neighborhoods.py"))
host=sides["host"];lib=sides["lib"]
support=runpy.run_path(str(HERE/"root-link-support.py"))["support"]
pivot=runpy.run_path(str(HERE/"diamond-pivot.py"))
proof=runpy.run_path(str(HERE/"six-clique-proofbook.py"))

def formula(mask,low,high,maximum,profiles=False):
    state=lib["State"](31)
    for j in range(15):state.block((0,1+2*j,2+2*j),int(j<7))
    optional=[]
    for i,j in combinations(range(7),2):
        crossed=int(bool(mask&sides["signed_pairs"](7).get((i,j),0)))
        for k in (0,1):
            u=1+2*i+k
            state.paint(u,1+2*j+(k^crossed^1),0)
            optional.append((u,1+2*j+(k^crossed)))
    if high==0:
        for u,v in optional:state.paint(u,v,1)
    bounds=[(7,7)]+[(5,10)]*30
    if maximum==7:
        for u in range(1,15):
            # A point on this side has codegree 7 minus its incident deletions.
            bounds[u]=(max(5,7-high),10)
    support(state,bounds,lib["Impossible"])
    bounds=pivot["tighten31"](state,bounds,lib["Impossible"])
    populations=None
    if profiles:
        tag="conditional-31-maximum-seven.json" if maximum==7 else "high-root31-degree-sample.json"
        ps=json.loads((HERE/tag).read_text())["signedProfiles"]
        populations={tuple(p.get(str(15-d if flip else d),0) for d in range(11)) for p in ps for flip in (False,True)}
    f,edges,triples=host["solve"](state,bounds,"glucose4",0,compile_only=True,clique_cuts=True,
        maximal_links=4,tight_four=True,maximum_codegree=maximum,codegree_roots=1,
        profiles=populations,profile_roots=1,high_neighborhoods=True)
    # The host compiler may substitute fixed edge literals. Reintroduce the
    # known edge units before placing a cardinality constraint on these variables.
    missing=[]
    for u,v in optional:
        e=edges[u][v];missing.append(-e)
        if state.g[0][u]>>v&1:f.append([-e])
        elif state.g[1][u]>>v&1:f.append([e])
    top=max(abs(k) for row in f for k in row);pool=host["IDPool"](start_from=top+1)
    f.extend(host["CardEnc"].atmost(missing,bound=high,vpool=pool).clauses)
    if low:f.extend(host["CardEnc"].atleast(missing,bound=low,vpool=pool).clauses)
    return f,state,triples

if __name__=="__main__":
    import gzip
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("out",type=Path)
    p.add_argument("--low",type=int,default=0);p.add_argument("--high",type=int,default=0)
    p.add_argument("--maximum",type=int,choices=(7,8),default=7);p.add_argument("--profiles",action="store_true")
    p.add_argument("--indices",type=int,nargs="+");p.add_argument("--slice",type=int,nargs=2,default=(0,1))
    p.add_argument("--archive",type=Path);p.add_argument("--budget",type=int,default=16000)
    p.add_argument("--replay",action="store_true");z=p.parse_args()
    masks=json.loads((HERE/"neighborhood-orbits-31.json").read_text())["7"]
    rows={}
    for i in (z.indices or range(len(masks)))[z.slice[0]::z.slice[1]]:
        try:
            f,state,triples=formula(masks[i][0],z.low,z.high,z.maximum,z.profiles)
            path=z.archive/f"g{i}.json.gz" if z.archive else None
            if z.replay:
                with gzip.open(path,"rt",encoding="ascii") as stream:steps=json.load(stream)
                proof["check"](f,steps);rows[i]=["replayed",len(steps)]
            else:
                with host["Solver"](name="glucose4",bootstrap_with=f,with_proof=bool(path)) as sat:
                    sat.conf_budget(z.budget);res=sat.solve_limited()
                    rows[i]=[{False:"UNSAT",None:"UNKNOWN",True:"model found"}[res],sat.accum_stats()["conflicts"]]
                    if res:
                        selected=set(sat.get_model());blocks=dict(state.blocks)
                        blocks.update({t:c for lit,(t,c) in triples.items() if lit in selected})
                        color={e:c for t,c in blocks.items() for e in combinations(t,2)}
                        assert len(blocks)==155 and len(color)==465
                        assert all(v in t or any(color[tuple(sorted((v,w)))]!=c for w in t)
                                   for v in range(31) for t,c in blocks.items())
                        rows[i]=["verified host",sorted(blocks.items())]
                    if res is False and path:
                        steps=[r for r in sat.get_proof() or [] if not r.startswith("d ")]
                        steps=steps[:steps.index("0")+1] if "0" in steps else steps+["0"]
                        proof["check"](f,steps);path.parent.mkdir(parents=True,exist_ok=True)
                        with gzip.open(path,"xt",encoding="ascii") as stream:json.dump(steps,stream)
        except lib["Impossible"] as err:rows[i]=["propagation: "+str(err),0]
        z.out.write_text(json.dumps(rows,separators=(",",":"))+"\n")
    print(len(rows),Counter(v[0] for v in rows.values()),flush=True)
