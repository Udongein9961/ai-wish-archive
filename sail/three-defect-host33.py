"""Group related three-deletion sides around one saturated leaf with fixed exterior mates."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import argparse
import gzip
import json
import runpy
from threading import Timer

HERE=Path(__file__).resolve().parent
ctx=runpy.run_path(str(HERE/'three-defect-compact33.py'))
first=runpy.run_path(str(HERE/'one-deletion-host33.py'))
lib=first['lib'];check=first['checker']


def catalog(rows,batch,wanted=None):
    groups=defaultdict(list);normal={}
    for case,(key,weights,reason,members) in enumerate(rows):
        if reason is not None:continue
        mask,*ends=map(int,key.split('/'));D=tuple(zip(ends[::2],ends[1::2]))
        aut=ctx['automorphisms'](mask)
        for j in range(16):
            if (mask,j) not in normal:
                a=min(p[j] for p in aut);normal[mask,j]=(a,[p for p in aut if p[j]==a])
        roots=[j for j in range(16) if j not in ends]
        root=min(roots,key=lambda j:(weights[j].bit_count(),normal[mask,j][0],bool(weights[j]&8),j))
        a,actions=normal[mask,root]
        def marks(p):
            return tuple(sorted(tuple(sorted((p[x],p[y]))) for x,y in D))
        transform=min(actions,key=marks);deleted=marks(transform)
        opts=[0]*16
        for j,w in enumerate(weights):opts[transform[j]]=w
        for deg in (8,9,10):
            if weights[root]>>(deg-6)&1 and (wanted is None or (case,deg) in wanted):
                groups[mask,a,deg,deleted[0]].append((case,deleted,opts))
    result=[]
    for (m,j,d,prefix),sets in sorted(groups.items()):
        sets.sort(key=lambda item:item[1])
        for start in range(0,len(sets),batch):result.append((m,j,d,sets[start:start+batch]))
    return result


def formula(mask,root,deg,sets,shared_mates=False,compatible_mates=False,mate_partition=None):
    full=[h>>1 for h in ctx['side'](mask)[1:]]
    allred={(a,b) for a,b in combinations(range(16),2) if full[a]>>b&1 and a//2!=b//2}
    deleted=[set(item[1]) for item in sets]
    possible=set.union(*deleted);certain=set.intersection(*deleted)
    assert all(all(root not in e for e in D) for D in deleted)
    ds=[(8,8)]
    for j in range(16):
        allowed=[d for d in range(6,11) if any(row[2][j]>>(d-6)&1 for row in sets)]
        ds.append((min(allowed),max(allowed)))
    ds.extend([(6,10)]*16);ds[root+1]=(deg,deg)
    st=lib['lib']['State'](33)
    for i in range(8):st.block((0,2*i+1,2*i+2),1)
    for v in range(17,33):st.paint(0,v,0)
    for a,b in combinations(range(16),2):
        if a//2==b//2:continue
        if (a,b) not in allred or (a,b) in certain:st.paint(a+1,b+1,0)
        elif (a,b) not in possible:st.paint(a+1,b+1,1)
    near=[v for v in range(16) if full[root]>>v&1 and v//2!=root//2]
    for j,v in enumerate(near):st.block((1+root,1+v,17+j),1)
    end=24+2*(deg-8)
    for j in range(24,end,2):st.block((1+root,j,j+1),1)
    for j in range(end,33):st.paint(root+1,j,0)
    if mate_partition is not None:
        assert len(sets)==1 and len(mate_partition)<=33-end
        for k,group in enumerate(mate_partition):
            for a,b in group:
                v,w=near[a],near[b]
                assert full[v]>>w&1 and tuple(sorted((v,w))) not in possible
                st.block((1+v,1+w,end+k),1)
    elif shared_mates or compatible_mates:
        # Among root's seven cross-neighbors, a red edge vw whose color is
        # fixed must have a mate outside the side, blue to the marked leaf.
        # For a fixed v all such mates differ. The fresh blue exterior
        # vertices have not yet received any distinct labels.
        subgraph={v:sorted(w for w in near if v!=w and full[v]>>w&1 and tuple(sorted((v,w))) not in possible) for v in near}
        v=max(near,key=lambda p:len(subgraph[p]));marks=[(v,w) for w in subgraph[v]]
        if compatible_mates:
            edges=[(x,y) for x,y in combinations(near,2) if y in subgraph[x]]
            def conflict(p,q):
                a,b=p;c,d=q
                return bool(set(p)&set(q) or any(v in subgraph[a] and v in subgraph[b] for v in q)
                            or any(v in subgraph[c] and v in subgraph[d] for v in p))
            def visit(picked,pending):
                nonlocal marks
                if len(picked)>len(marks):marks=picked
                while len(picked)+len(pending)>len(marks):
                    e=pending[0];pending=pending[1:]
                    visit(picked+[e],[f for f in pending if conflict(e,f)])
            visit([],edges)
        if len(marks)>33-end:raise lib['lib']['Impossible']('too few blue exterior mates at the marked leaf')
        for k,(v,w) in enumerate(marks):st.block((1+v,1+w,end+k),1)
    st.propagate(ds);lib['support'](st,ds,lib['lib']['Impossible'])
    f,variables,_=lib['host']['solve'](st,ds,'glucose4',0,compile_only=True,
        maximum_codegree=8,codegree_roots=0,maximal_links=4,tight_four=True,
        clique_cuts=True,seven_cap=True,density_roots=1)
    top=max(abs(v) for row in f for v in row)
    selectors=[]
    for k,D in enumerate(deleted):
        flag=top+k+1;selectors.append(flag)
        for i,j in sorted(possible-certain):
            c=int((i,j) not in D)
            if st.g[1-c][i+1]>>(j+1)&1:f.append([-flag]);break
            if not st.g[c][i+1]>>(j+1)&1:f.append([-flag,(1 if c else -1)*variables[i+1][j+1]])
    f.append(selectors)
    return f


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('book',type=Path)
    p.add_argument('--id-file',type=Path)
    p.add_argument('--shared-mates',action='store_true')
    p.add_argument('--compatible-mates',action='store_true')
    p.add_argument('--batch',type=int,default=10);p.add_argument('--slice',type=int,nargs=2,default=(0,1))
    p.add_argument('--count',action='store_true');p.add_argument('--seconds',type=int,default=50)
    p.add_argument('--replay',action='store_true');p.add_argument('--replay-present',action='store_true')
    a=p.parse_args();rows=json.loads((HERE/'three-deletion-orbits33.json').read_text())['orbits']
    wanted={tuple(pair) for pair in json.loads(a.id_file.read_text())['open']} if a.id_file else None
    groups=catalog(rows,a.batch,wanted)
    print(len(groups),'groups',sum(len(g[3]) for g in groups),'leaf-degree cases',flush=True)
    if a.count:raise SystemExit
    seen={};target=set()
    if a.book.exists():
        with gzip.open(a.book,'rt') as inp:
            for i,ids,tr in map(json.loads,inp):assert i not in seen;seen[i]=ids,tr
    for i,(m,j,d,sets) in enumerate(groups):
        if i%a.slice[1]!=a.slice[0]:continue
        target.add(i);ids=[r[0] for r in sets]
        if i in seen:
            assert seen[i][0]==ids
            if not (a.replay or a.replay_present):continue
        elif a.replay_present:continue
        try:f=formula(m,j,d,sets,a.shared_mates,a.compatible_mates)
        except lib['lib']['Impossible'] as exc:
            tr=str(exc)
            if a.replay or a.replay_present:assert tr==seen[i][1]
        else:
            if a.replay or a.replay_present:check['check'](f,seen[i][1]);continue
            with check['Solver'](name='glucose4',bootstrap_with=f,with_proof=True) as sat:
                timer=Timer(a.seconds,sat.interrupt);timer.start()
                try:result=sat.solve_limited(expect_interrupt=True)
                finally:timer.cancel();timer.join()
                if result is not False:print(i,'unresolved',flush=True);continue
                tr=[]
                for line in sat.get_proof() or []:
                    if not line.startswith('d '):tr.append(line)
                    if line=='0':break
                if not tr or tr[-1]!='0':tr.append('0')
            check['check'](f,tr)
        if not (a.replay or a.replay_present):
            with gzip.open(a.book,'at') as out:out.write(json.dumps([i,ids,tr],separators=(',',':'))+'\n')
        print(i,len(ids),'propagation' if isinstance(tr,str) else len(tr),flush=True)
    if a.replay:assert set(seen)==target
    if a.replay_present:assert set(seen)<=target
