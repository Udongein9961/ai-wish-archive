"""Choose a native seven-block side maximizing saturated spokes to ordinary endpoints."""
from collections import Counter
import json
from pathlib import Path


def ceil_div(a,b):
    return -(-a//b)


def basic_hits(profile):
    ordinary=profile[7]+profile[8]
    e3=profile[6]+profile[9]
    e5=profile[5]+profile[10]
    assert ordinary+e3+e5==31 and ordinary>0
    base=2*ordinary+6*e3+50*e5
    cross=profile[7]*profile[8]
    return max(3,ceil_div(base,ordinary),ceil_div(cross+base,2*ordinary))


def required_hits(profile):
    r,b=profile[7],profile[8]
    m=r+b
    u,v=profile[6]+profile[9],profile[5]+profile[10]
    base=2*m+6*u+50*v
    external=(min(r,profile[9]*min(18,r)+profile[10]*min(20,r))+
              min(b,profile[6]*min(18,b)+profile[5]*min(20,b)))
    # Every strong ordinary incidence toward an exceptional point is outside
    # the ordinary-ordinary count, regardless of whether its edge is saturated.
    exceptional_unused=sum(profile[d]*(max(0,2*d-r-(u+v-1))+
                            max(0,2*(15-d)-b-(u+v-1))) for d in (5,6,9,10))
    # The parity argument also excludes the two monochromatic degree-class
    # boundary populations that survive the numerical test at h=3.
    for h in range(max(4,basic_hits(profile)),15):
        forced=sum(s*max(0,15-s-u-v-h) for s in (r,b))
        unused=max(0,r*b-h*m,forced)+exceptional_unused
        if base+unused>h*m:continue
        if h%2 and base+unused>(h-1)*m+external:continue
        return h
    raise AssertionError("no native seven-block center can attain the prescribed bound")


def impose(state,bounds,roots,profiles,classes,edges,pool,formula,thresholds,triples,minimum=required_hits):
    assert state.n==31 and bounds[0]==(7,7) and bounds[1] in ((7,7),(8,8)) and roots==2
    pairs=[tuple(x for x in t if x) for t,c in state.blocks.items() if c and 0 in t]
    assert len(pairs)==7 and state.g[1][0].bit_count()==14
    flags=[]
    for pair in pairs:
        for x in pair:
            if x==1:
                continue
            flag=pool.id()
            flags.append(flag)
            formula.append([-flag]+[classes[x,d] for d in (7,8) if (x,d) in classes])
            for other in pairs:
                if x in other or any(state.g[1][x]>>y&1 for y in other):
                    continue
                formula.append([-flag]+[edges[x][y] for y in other if not state.g[0][x]>>y&1])
    negatives=thresholds([-v for v in flags])
    for selected,profile in profiles:
        needed=minimum(profile)-1
        assert needed>=0
        if needed>len(flags):formula.append([-selected])
        elif needed:formula.append([-selected,-negatives[len(flags)-needed]])


if __name__=="__main__":
    path=Path(__file__).with_name("conditional-31-maximum-seven.json")
    profiles=json.loads(path.read_text())["signedProfiles"]
    pop=[[p.get(str(d),0) for d in range(11)] for p in profiles]
    for fn in (basic_hits,required_hits):
        print(fn.__name__,dict(sorted(Counter(fn(row) for row in pop).items())))
