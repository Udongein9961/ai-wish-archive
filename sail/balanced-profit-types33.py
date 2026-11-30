"""All locally admissible degree compositions of profitable balanced neighborhoods."""
from collections import Counter
from pathlib import Path
import argparse
import gzip
import json
import os
import runpy

os.environ['OPENBLAS_NUM_THREADS']='1'
HERE=Path(__file__).resolve().parent
local=runpy.run_path(str(HERE/'neighbor-types.py'))


def types(source,profit,both_cap=None,root_support=None,minimum=3):
    Ns=set()
    for N in source:
        row=tuple(N.get(str(i),0) for i in range(6,11));Ns.update((row,row[::-1]))
    packed=local['packing_test']((),high_sample_profit=((10,8),))
    G=tuple(range(6,11));answer=set()
    for N in Ns:
        if not N[2]:continue
        red=sum(i*v for i,v in zip(G,N))//3;blue=176-red
        bounds=tuple(n-int(i==8) for i,n in zip(G,N))
        for R in local['compositions'](bounds,16):
            B=tuple(n-r for n,r in zip(bounds,R))
            Pi=8+sum((i-8)*r for i,r in zip(G,R))-(red-88)
            if Pi<profit:continue
            if both_cap is not None and max(Pi,Pi-(red-88))>both_cap:continue
            if root_support is not None and (N,R) not in root_support:continue
            fr=sum(i*r for i,r in zip(G,R));fb=sum((16-i)*b for i,b in zip(G,B))
            sR,sB=2*red-fr,2*blue-fb;total=288-fr-fb
            lr,hr=local['allowed_u'](sR,8,red,8,G,B)
            lb,hb=local['allowed_u'](sB,8,blue,8,[16-i for i in G],R)
            if (sR+sB-total)%2:continue
            for ur in range(max(lr,total-hb),min(hr,total-lb)+1,2):
                ub=total-ur;dr=(3*sB-ub)//2-56;db=(3*sR-ur)//2-56
                if min(dr,db)<minimum:continue
                H=(sB-ub)//2
                assert H-dr==Pi
                if not (packed(8,dr,H) and packed(8,db,(sR-ur)//2)):continue
                if not 16<=128-2*dr<=sum(min(i,8)*r for i,r in zip(G,R)):continue
                if not 16<=128-2*db<=sum(min(16-i,8)*b for i,b in zip(G,B)):continue
                answer.add((dr,H,*R))
    return sorted(answer)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--profit',type=int,default=9);p.add_argument('--cap',type=int);p.add_argument('--support',type=Path)
    p.add_argument('--minimum',type=int,default=3)
    p.add_argument('--replay',action='store_true');a=p.parse_args()
    support=None
    if a.support:
        with (gzip.open(a.support,'rt') if a.support.suffix=='.gz' else a.support.open()) as stream:
            support={(tuple(n),tuple(r)) for n,r in json.load(stream)['open']}
    rows=types(json.loads(a.source.read_text())['signedProfiles'],a.profit,a.cap,support,a.minimum);result=[list(row) for row in rows]
    if a.replay:assert result==json.loads(a.output.read_text())
    else:a.output.write_text(json.dumps(result,separators=(',',':'))+'\n')
    print(len(rows),'types',Counter(h-d for d,h,*_ in rows),'deficits',Counter(r[0] for r in rows),flush=True)
