"""Propagate necessary host and pair-color conditions for each three-star intersection type."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import argparse
import json
import runpy

types=runpy.run_path(str(Path(__file__).with_name("core-matching-types.py")))


class Impossible(Exception):
    pass


def bits(mask):
    while mask:
        bit=mask&-mask
        yield bit.bit_length()-1
        mask-=bit


class State:
    def __init__(self,n):
        self.n=n
        self.all=(1<<n)-1
        self.g=[[0]*n for _ in range(2)]
        self.free=[self.all^(1<<x) for x in range(n)]
        self.blocks={}
        self.forbidden={}
        self.changed=False

    def paint(self,x,y,c):
        if self.g[1-c][x]>>y&1:
            raise Impossible("opposite pair colors")
        if not self.g[c][x]>>y&1:
            self.g[c][x]|=1<<y
            self.g[c][y]|=1<<x
            self.changed=True

    def block(self,t,c):
        t=tuple(sorted(t))
        if self.blocks.get(t)==c:
            return
        if self.forbidden.get((t[0],t[1],c),0)>>t[2]&1:
            raise Impossible("forbidden block")
        for x,y in combinations(t,2):
            if not self.free[x]>>y&1:
                raise Impossible("repeated pair")
            self.free[x]^=1<<y
            self.free[y]^=1<<x
            self.paint(x,y,c)
        self.blocks[t]=c
        self.changed=True

    def candidates(self,x,y,c):
        g=self.g[c]
        other=self.g[1-c]
        possible=(self.free[x]&self.free[y])&~(other[x]|other[y]|self.forbidden.get((min(x,y),max(x,y),c),0))
        for z in bits(g[x]&g[y]):
            possible&=~g[z]
        return possible

    def forbid(self,t,c):
        a,b,d=sorted(t)
        if self.blocks.get((a,b,d))==c:
            raise Impossible("excluded fixed block")
        for x,y,z in ((a,b,d),(a,d,b),(b,d,a)):
            key=x,y,c
            self.forbidden[key]=self.forbidden.get(key,0)|(1<<z)

    def propagate(self,degrees):
        n=self.n
        self.changed=True
        while self.changed:
            self.changed=False
            for (a,b,c),color in self.blocks.items():
                g=self.g[color]
                for x,y,z in ((a,b,c),(a,c,b),(b,c,a)):
                    for v in bits(g[x]&g[y]&~(1<<z)):
                        self.paint(z,v,1-color)
            for x,(low,high) in enumerate(degrees):
                for c,limit in ((1,2*high),(0,n-1-2*low)):
                    used=self.g[c][x].bit_count()
                    if used>limit:
                        raise Impossible("degree bound")
                    if used==limit:
                        for y in bits(self.all&~(self.g[0][x]|self.g[1][x]|(1<<x))):
                            self.paint(x,y,1-c)
            for x,y in combinations(range(n),2):
                for c in (0,1):
                    if self.g[c][x]>>y&1:
                        g=self.g[c]
                        cap=min(degrees[i][1] if c else (n-1)//2-degrees[i][0] for i in (x,y))
                        common=(g[x]&g[y]).bit_count()
                        if common>cap:
                            raise Impossible("pair codegree")
                        if common==cap:
                            for u,v in ((x,y),(y,x)):
                                for z in bits(g[u]&~(g[v]|(1<<v))):
                                    self.paint(v,z,1-c)
                if not self.free[x]>>y&1:
                    continue
                options=[0 if self.g[1-c][x]>>y&1 else self.candidates(x,y,c) for c in (0,1)]
                if not any(options):
                    raise Impossible("uncovered pair")
                if not all(options):
                    c=int(bool(options[1]))
                    self.paint(x,y,c)
                    if options[c].bit_count()==1:
                        self.block((x,y,options[c].bit_length()-1),c)


def prepare(n,links,case,profiles):
    design=State(n)
    edges=[(i,j) for i,j in combinations(range(6),2) if j<5 or i<links]
    for i,j in combinations(range(6),2):
        design.paint(i,j,int((i,j) in edges))
    for y,(i,j) in enumerate(edges,6):
        design.block((i,j,y),1)
    base=6+len(edges)
    stars,_=types["marked_edges"](case)
    known=[5+len(s) for s in stars]
    for i,star in enumerate(stars):
        for u,v in star:
            design.block((i,base+u,base+v),1)
        for x in range(n):
            if x!=i and not design.g[1][i]>>x&1:
                design.paint(i,x,0)
    required=Counter(known)
    possible=[p for p in profiles if all(p[d]>=k for d,k in required.items())]
    if not possible:
        raise Impossible("degree population")
    remaining=[d for d in range(11) if any(p[d]>required[d] for p in possible)]
    bounds=[(d,d) for d in known]+[(min(remaining),max(remaining))]*(n-3)
    return design,bounds


def degree_profiles(n):
    rows=json.loads(Path(__file__).with_name(f"neighbor-types-{n}.json").read_text())["signedProfiles"]
    return {tuple(row.get(str((n-1)//2-i if flip else i),0) for i in range(11))
            for row in rows for flip in (False,True)}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("n",type=int,choices=(31,33))
    cli.add_argument("links",nargs="+",type=int,choices=(3,4,5))
    cli.add_argument("--out",type=Path)
    args=cli.parse_args()
    report={}
    profiles=degree_profiles(args.n)
    for links in args.links:
        outcomes={}
        for i,case in enumerate(types["cases"](args.n,links)):
            try:
                design,bounds=prepare(args.n,links,case,profiles)
                design.propagate(bounds)
                result="open"
            except Impossible as err:
                result=str(err)
            outcomes[i]=result
        print(args.n,links,dict(Counter(outcomes.values())),flush=True)
        report[links]=outcomes
    if args.out:
        args.out.write_text(json.dumps(report,separators=(",",":"))+"\n")
