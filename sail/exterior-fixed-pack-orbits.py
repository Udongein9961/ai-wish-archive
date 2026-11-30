"""Fix an entire opposite-color internal block set up to marked-graph automorphisms."""
import argparse
import json
from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parent
family=runpy.run_path(str(HERE/"packing-family-exterior.py"))


def orbit_cover(adj,domains,count):
    group=family["master"]["automorphisms"](adj,domains,())
    packs=set(family["packings"](adj,count))
    pending=set(packs);reps=[]
    while pending:
        t=min(pending)
        images={tuple(sorted(tuple(sorted(g[x] for x in tri)) for tri in t)) for g in group}
        assert images<=pending
        pending-=images;reps.append((t,len(images)))
    assert sum(size for _,size in reps)==len(packs)
    return reps


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("input",type=Path);p.add_argument("index",type=int)
    p.add_argument("out",type=Path);p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--order",type=int,required=True);p.add_argument("--slice",type=int,nargs=2,default=(0,1))
    p.add_argument("--replay",action="store_true");p.add_argument("--resume",action="store_true")
    p.add_argument("--landmarks",nargs="+",type=int,default=())
    z=p.parse_args();data=json.loads(z.input.read_text())
    a,ds,rs=family["inputs"](data,z.order,z.index);z.archive.mkdir(parents=True,exist_ok=True)
    out=json.loads(z.out.read_text()) if z.resume and z.out.exists() else {}
    for h in sorted({r[2] for r in rs}):
        rs_h=[r for r in rs if r[2]==h]
        reps=orbit_cover(a,ds,h)
        print(h,len(reps),sum(size for _,size in reps),flush=True)
        for i in range(z.slice[0],len(reps),z.slice[1]):
            key=f"h{h}-p{i}"
            if key in out:continue
            t,size=reps[i];cert=z.archive/f"{key}.json"
            v=family["master"]["model"](a,ds,rs_h,pack=t,fixed=True,order=z.order,certificate=cert,
                replay=z.replay or cert.exists(),advanced=True,clique_cuts=True,mate_transport=True,
                allowed_packs=[t],dual_first=True,landmarks=z.landmarks)
            closed=v.get("status")==2 or v.get("rhs",0)<0
            out[key]=dict(packing=t,size=size,closed=closed)
            z.out.write_text(json.dumps(out,separators=(",",":"))+"\n")
            print(i,size,closed,flush=True)
