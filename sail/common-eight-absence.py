"""Conditional host constraints for a maximum-eight pair when the other endpoint type is absent."""
from itertools import combinations
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent


def data(forbidden):
    table=json.loads((HERE/f'max-eight-without-{forbidden}-33.json').read_text())
    hist=set()
    for row in table['signedProfiles']:
        d=tuple(row.get(str(i),0) for i in range(6,11))
        hist.update(((0,)*6+d,(0,)*6+d[::-1]))
    return sorted(hist)


def impose(forbidden):
    wanted=tuple(map(int,forbidden))
    def callback(st,bounds,fixed,assign,matrix,triples,pool,formula,thresholds,force_count):
        def choice(v,d):
            if v<fixed:return () if bounds[v]==(d,d) else None
            if (v,d) not in assign:return None
            return (-assign[v,d],)
        for x,y in combinations(range(st.n),2):
            for c in (0,1):
                own=st.g[c];opp=st.g[1-c];sign=1 if c else -1
                if opp[x]>>y&1:continue
                guards=[]
                for d,e in sorted({wanted,wanted[::-1]}):
                    u=choice(x,d if c else 16-d);v=choice(y,e if c else 16-e)
                    if u is not None and v is not None:guards.append(u+v)
                if not guards:continue
                k=(own[x]&own[y]).bit_count()
                remaining=7-k
                possible=st.all&~(opp[x]|opp[y]|(1<<x)|(1<<y))
                if possible.bit_count()<=7:continue
                if x>=fixed and k<5:continue
                guard_color=() if own[x]>>y&1 else (-sign*matrix[x][y],)
                if remaining<0:
                    for guard in guards:formula.append(list(guard_color+guard))
                    continue
                values=[]
                for v in range(st.n):
                    if not possible>>v&1 or (own[x]&own[y])>>v&1:continue
                    required=[sign*matrix[u][v] for u in (x,y) if not own[u]>>v&1]
                    if len(required)==1:values.append(required[0])
                    else:
                        p=pool.id();formula.append([p,*(-s for s in required)]);values.append(p)
                counts=thresholds(values)
                if remaining<len(counts):
                    for guard in guards:formula.append([*guard_color,*guard,-counts[remaining]])
    return callback
