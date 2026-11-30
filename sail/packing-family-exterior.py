"""Exterior incidence equations keeping the full list of possible internal block packings."""
import argparse
from pathlib import Path
import json
import runpy

HERE=Path(__file__).resolve().parent
master=runpy.run_path(str(HERE/"seven-exterior-master31.py"))
packings=runpy.run_path(str(HERE/"seven-perfect-host31.py"))["packings"]


def inputs(data,order,i):
    if "graphs" in data:
        _,_,adj,ds,ids=data["graphs"][i]
        return adj,ds,[data["rows"][j] for j in ids]
    # In the (1,31,1) population orient the unique 7/9 edge red.
    # The red seven-block root has thirteen balanced and one degree-nine neighbor.
    m,word,_=data["cases"][i]
    graph=runpy.run_path(str(HERE/"seven-weak-graph31.py"))["graph"](m,word)
    return graph,[24]*14,[([0,0,1,31,1,0],[0,0,0,13,1,0],10+word.bit_count())]


def run(data,i,order,archive,replay,depth,clique_cuts=False,point=None,mate_transport=False,landmarks=(),small_set_cuts=True):
    a,ds,rows=inputs(data,order,i)
    out={};folder=archive/f"g{i}"
    if point is not None:
        assert order==33 and 0<=point<14
        ds=[16 if x==point else 8 for x in range(14)]
        folder=folder/f"point{point}"
    folder.mkdir(parents=True,exist_ok=True)
    book=folder/"tree.json"
    saved=json.loads(book.read_text()) if replay else {}
    def branch(group,rs,name,level):
        forced=sorted(set.intersection(*(set(ts) for ts in group)))
        node=dict(packings=len(group),forced=len(forced));out[name]=node
        path=folder/f"{name}.json"
        if not replay or saved[name].get("excluded"):
            v=master["model"](a,ds,rs,pack=forced,fixed=len(forced)==len(group[0]),order=order,
                certificate=path,advanced=True,replay=replay or path.exists(),allowed_packs=group,dual_first=True,clique_cuts=clique_cuts,mate_transport=mate_transport,landmarks=landmarks,small_set_cuts=small_set_cuts)
            if v.get("status")==2 or v.get("rhs",0)<0:
                node["excluded"]=True
                if not replay:book.write_text(json.dumps(out)+"\n")
                return True
        if len(group)==1 or level==depth:return False
        from collections import Counter
        freq=Counter(t for ts in group for t in ts)
        cut=min((t for t in freq if freq[t]!=len(group)),key=lambda t:(abs(2*freq[t]-len(group)),t))
        node["split"]=cut
        left=branch([ts for ts in group if cut not in ts],rs,name+"0",level+1)
        right=branch([ts for ts in group if cut in ts],rs,name+"1",level+1)
        return left and right
    done=True
    for h in sorted({r[2] for r in rows}):
        rs=[r for r in rows if r[2]==h];family=sorted(packings(a,h));tag=f"h{h}"
        if family:
            result=branch(family,rs,tag,0);done=done and result
        else:out[tag]=dict(packings=0)
    if replay:
        assert json.loads(json.dumps(out))==saved
    else:book.write_text(json.dumps(out)+"\n")
    return dict(closed=done,internalCounts=sorted({r[2] for r in rows}),nodes=len(out))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("input",type=Path);p.add_argument("out",type=Path)
    p.add_argument("--order",choices=(31,33),type=int,required=True);p.add_argument("--archive",required=True,type=Path)
    p.add_argument("--indices",type=int,nargs="+");p.add_argument("--slice",nargs=2,type=int,default=(0,1))
    p.add_argument("--depth",type=int,default=2);p.add_argument("--replay",action="store_true");p.add_argument("--resume",action="store_true")
    p.add_argument("--clique-cuts",action="store_true");p.add_argument("--pointed",action="store_true")
    p.add_argument("--mate-transport",action="store_true")
    p.add_argument("--landmarks",type=int,nargs="+",default=())
    z=p.parse_args();data=json.loads(z.input.read_text())
    indices=z.indices if z.indices is not None else range(len(data["graphs"] if "graphs" in data else data["cases"]))
    out=json.loads(z.out.read_text()) if z.resume and z.out.exists() else {}
    for i in indices[z.slice[0]::z.slice[1]]:
        if str(i) in out:continue
        if z.pointed:
            assert z.order==33
            a,ds,_=inputs(data,z.order,i);group=master["automorphisms"](a,ds,())
            reps=sorted({min(g[x] for g in group) for x in range(len(a))})
            cases={x:run(data,i,z.order,z.archive,z.replay,z.depth,z.clique_cuts,x,z.mate_transport,z.landmarks) for x in reps}
            out[str(i)]=dict(closed=all(v["closed"] for v in cases.values()),points=cases)
        else:
            out[str(i)]=run(data,i,z.order,z.archive,z.replay,z.depth,z.clique_cuts,mate_transport=z.mate_transport,landmarks=z.landmarks)
        z.out.write_text(json.dumps(out,separators=(",",":"))+"\n");print(i,out[str(i)],flush=True)
