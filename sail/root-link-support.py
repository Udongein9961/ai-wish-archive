"""Perfect matching consistency for each point with completely determined pair colors."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import runpy

lib=runpy.run_path(str(Path(__file__).with_name("core-extension-sieve.py")))
bits=lib["bits"]


def matcher(adj):
    @lru_cache(None)
    def possible(mask):
        if not mask:
            return True
        u=min(bits(mask),key=lambda x:(adj[x]&mask).bit_count())
        return any(possible(mask^(1<<u)^(1<<v)) for v in bits(mask&adj[u]))
    return possible


def support(state,bounds,impossible,probe_pairs=True):
    while True:
        state.propagate(bounds)
        changed=False
        for u in range(state.n):
            if (state.g[0][u]|state.g[1][u]).bit_count()!=state.n-1:
                continue
            for c in (0,1):
                side=state.g[c][u]
                left=side&state.free[u]
                if not left:
                    continue
                adj=[0]*state.n
                for x in bits(left):
                    adj[x]=left&state.candidates(u,x,c)
                assert all(adj[y]>>x&1 for x in bits(left) for y in bits(adj[x]))
                possible=matcher(adj)
                if not possible(left):
                    raise impossible("a completed color neighborhood has no perfect matching")
                for x in bits(left):
                    for y in bits(adj[x]&~((1<<(x+1))-1)):
                        if not possible(left^(1<<x)^(1<<y)):
                            state.forbid((u,x,y),c)
                            changed=True
                if probe_pairs:
                    for x,y in combinations(bits(side),2):
                        if (state.g[c][x]|state.g[1-c][x])>>y&1:
                            continue
                        # If xy receives c, pairing x with any c-neighbor of y
                        # creates a sail at y, and conversely for a pair at y.
                        bad_x=adj[x]&state.g[c][y]
                        bad_y=adj[y]&state.g[c][x]
                        if not (bad_x or bad_y):
                            continue
                        restricted=adj[:]
                        for a,bad in ((x,bad_x),(y,bad_y)):
                            restricted[a]&=~bad
                            for z in bits(bad):
                                restricted[z]&=~(1<<a)
                        if not matcher(restricted)(left):
                            state.paint(x,y,1-c)
                            changed=True
                possible.cache_clear()
        if not changed:
            return


if __name__=="__main__":
    import json
    data=json.loads((Path(__file__).parent/"nine-certificates/n27-r3-b0000-f0/blocks.json").read_text())
    for seed in range(4):
        state=lib["State"](27)
        for j,(t,c) in enumerate(data):
            if (j+seed)%4==0:
                state.block(t,int(c))
            for x,y in combinations(sorted(t),2):
                if x<4 or (x*19+y*11+seed)%5==0:
                    state.paint(x,y,int(c))
        support(state,[(6,7)]*27,lib["Impossible"])
        for t,c in data:
            x,y,z=sorted(t)
            assert not state.forbidden.get((x,y,int(c)),0)>>z&1
            assert all(not state.g[1-int(c)][a]>>b&1 for a,b in combinations(t,2))
        print(seed,"agrees with the full order-27 witness",flush=True)
