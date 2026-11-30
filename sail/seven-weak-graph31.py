"""Enumerate exact minimum-deficit weak-side graphs for small deficits with degree and block conditions."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parent
core=runpy.run_path(str(HERE/"seven-side-deficit31.py"))


def graph(template,deleted):
    signs=core["native"]["signed_pairs"](7)
    adj=[1<<(u^1) for u in range(14)];pos=0
    for u in range(14):
        i,b=divmod(u,2)
        for j in range(i+1,7):
            v=2*j+(b^bool(template&signs.get((i,j),0)))
            if not deleted>>pos&1:adj[u]|=1<<v;adj[v]|=1<<u
            pos+=1
    return adj


def types(adj,lookup):
    out=[]
    for x,row in enumerate(adj):
        w=row.bit_count()
        if w==7:
            vs=[v for v in range(14) if v!=(x^1) and row>>v&1]
            g=sum(1<<j for j,(a,b) in enumerate(combinations(vs,2)) if adj[a]>>b&1)
            out.append(int(lookup[g])<<2)
        else:out.append(sum(1<<(d-5) for d in range(max(w,5),11)))
    return out


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("seed",type=Path)
    cli.add_argument("rows",type=Path);cli.add_argument("out",type=Path)
    cli.add_argument("--deficit",type=int,choices=(0,1,2),default=0);z=cli.parse_args()
    source=json.loads(z.rows.read_text());d=z.deficit
    rows=[(tuple(map(int,p.split(","))),tuple(v[:-1]),v[-1]) for p,data in source.items() for v in data.get(str(d),[])]
    lookup=core["permitted"](json.loads(z.seed.read_text()))
    masks=json.loads((HERE/"neighborhood-orbits-31.json").read_text())["7"]
    graphs=[];raw=0;hall_cache={}
    for i,(m,*_) in enumerate(masks):
        def visit(inc,bases,flips,ds,words,delta):
            global raw
            for w in words:
                raw+=1;a=graph(m,int(w));allowed=types(a,lookup)
                key=tuple(sorted(allowed))
                if key not in hall_cache:
                    hall=[(s,sum(v&~s==0 for v in allowed)) for s in range(1,63)]
                    hall_cache[key]=[k for k,(_,R,_) in enumerate(rows) if all(
                        n<=sum(R[j] for j in range(6) if s>>j&1) for s,n in hall if n)]
                short=hall_cache[key]
                if not short:continue
                tri=[t for t in combinations(range(14),3)
                     if all(not a[x]>>y&1 for x,y in combinations(t,2)) and
                     (a[t[0]]|a[t[1]]|a[t[2]])==(16383^sum(1<<x for x in t))]
                pairs={e for t in tri for e in combinations(t,2)}
                cap=sum(sum(x in e for e in pairs)//2 for x in range(14))//3
                passing=[k for k in short if rows[k][2]<=cap]
                if passing:graphs.append([i,int(w),a,allowed,passing])
        core["scan"](m,lookup,d,False,observe=visit)
    z.out.write_text(json.dumps(dict(deficit=d,raw=raw,rows=rows,graphs=graphs),separators=(",",":"))+"\n")
    print("complete sides",raw,"retained",len(graphs),flush=True)
