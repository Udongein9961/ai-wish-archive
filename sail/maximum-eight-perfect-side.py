"""Eight-pair complete matching signs checked simultaneously at their saturated vertices."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import argparse
import json
import runpy

HERE=Path(__file__).resolve().parent
local=runpy.run_path(str(HERE/'common-edge-lifts.py'))
canonical=local['edge']['canonical']


def analyze(snapshot):
    graphs=json.loads((HERE/'common-edge-graphs.json').read_text())
    orbit_table=json.loads((HERE/'neighborhood-orbits-31.json').read_text())['8']
    assert len(orbit_table)==243 and sum(w for _,w in orbit_table)==2**21
    ids={tuple(g):i for i,(g,_,_) in enumerate(graphs) if len(g)==7}
    open_low={int(k.split(',')[0]):set(v['open']) for k,v in snapshot.items() if k in ('8,8','9,8')}
    open_low[10]={i for g,i in ids.items() if (10,8) in local['degrees'](g)}
    output={}
    for mask,size in orbit_table:
        def sign(i,j):
            if i>j:i,j=j,i
            return 0 if i==0 else mask>>((i-1)*(14-i)//2+j-i-1)&1
        choices=[]
        for k in range(8):
            others=[i for i in range(8) if i!=k]
            g=tuple(sum(1<<j for j,v in enumerate(others) if u!=v and
                        sign(u,v)==sign(k,u)^sign(k,v)) for u in others)
            idx=ids.get(canonical(g),-1)
            choices.append([idx,[d for d,allowed in open_low.items() if idx in allowed]])
        if all(ds for _,ds in choices):
            output[mask]=choices
    return output


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('snapshot',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--replay',action='store_true');a=p.parse_args()
    answer=analyze(json.loads(a.snapshot.read_text()))
    result={'input':a.snapshot.name,'signatures':{str(m):v for m,v in answer.items()}}
    if a.replay:assert result==json.loads(a.out.read_text())
    else:a.out.write_text(json.dumps(result,separators=(',',':'))+'\n')
    print('surviving signatures',len(answer),'without degree ten',sum(all(any(d<10 for d in ds) for _,ds in x) for x in answer.values()))
    print('minimum number of red degree-ten neighbors',Counter(sum(2 for _,ds in x if min(ds)==10) for x in answer.values()))
