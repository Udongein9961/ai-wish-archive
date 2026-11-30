"""Resolve explicit high-profit side graphs by obligatory blue triples and a complete leaf row."""
from itertools import combinations
from pathlib import Path
import argparse
import gzip
import json
import runpy
from threading import Timer

HERE=Path(__file__).resolve().parent
proj=runpy.run_path(str(HERE/'balanced-profit33.py'))
sym=runpy.run_path(str(HERE/'three-defect-compact33.py'))
base=runpy.run_path(str(HERE/'three-defect-host33.py'))
mark=runpy.run_path(str(HERE/'edge-codegree-nine.py'))
lib=base['lib'];check=base['check'];zero=sym['previous']['zero']


def graph(mask,word):
    G=[g>>1 for g in sym['side'](mask)[1:]]
    es=[(u,v) for u,v in combinations(range(16),2) if u//2!=v//2 and G[u]>>v&1]
    for i,(u,v) in enumerate(es):
        if word>>i&1:G[u]^=1<<v;G[v]^=1<<u
    return G


def bounds(G,word,p,types,table):
    n=len(G);size=n//2;assert size in (7,8)
    gap=word.bit_count();pairs=list(combinations(range(7),2));opts=[]
    for u,row in enumerate(G):
        near=[v for v in range(n) if u//2!=v//2 and row>>v&1]
        if len(near)==7:
            small=sum(1<<k for k,(i,j) in enumerate(pairs) if G[near[i]]>>near[j]&1)
            opts.append(int(table[small]))
        else:opts.append(sum(1<<(r-6) for r in range(max(6,1+len(near)),11)))
    if not all(opts):return 'no allowed saturating degree',None
    H=[(1<<(n+1))-2,*[(r<<1)|1 for r in G]]
    bad=sym['obstruction'](H,opts,size)
    if bad:return list(bad),None
    # Check all seven-set densities, including subgraphs containing the red center.
    for seven in combinations(range(n+1),7):
        mask=sum(1<<v for v in seven);e=sum((H[v]&mask).bit_count() for v in seven)//2
        if not 3<=e<=18:return ['seven',*seven,e],None
    blue={e:1<<i for i,e in enumerate((e for e in combinations(range(n),2) if not G[e[0]]>>e[1]&1))}
    triangles=[t for t in combinations(range(n),3) if all(e in blue for e in combinations(t,2)) and
               all(any(G[v]>>x&1 for x in t) for v in range(n) if v not in t)]
    words=[sum(blue[e] for e in combinations(t,2)) for t in triangles]
    cap=zero['optimum'](words);need=p+gap
    if cap<need:return ['packing',cap],None
    forced=[t for i,t in enumerate(triangles) if zero['optimum'](words[:i]+words[i+1:])<need]
    for u in range(n):
        local=[w for w,t in zip(words,triangles) if u in t]
        limit=zero['optimum'](local)+(17-size)-(size-G[u].bit_count())
        opts[u]&=sum(1<<(r-6) for r in range(6,min(10,limit)+1))
    if not all(opts):return 'no degree after blue-block incidence',None
    retained=[row for row in types if row[0]==gap and need<=row[1]<=cap]
    # Hall inequalities on the five red-degree classes. For every subset,
    # the forced leaves must fit the class totals, even with one leaf fixed.
    subsets=range(1,31)
    def thresholds(fixed=None):
        values=opts.copy()
        if fixed is not None:u,d=fixed;values[u]=1<<(d-6)
        return [(s,sum((word&~s)==0 for word in values)) for s in subsets]
    def fits(row,constraints):
        return all(sum(row[2+j] for j in range(5) if s>>j&1)>=num for s,num in constraints)
    constraints=thresholds();retained=[r for r in retained if fits(r,constraints)]
    if not retained:return 'degree histograms',None
    for u in range(n):
        for d in range(6,11):
            if opts[u]>>(d-6)&1 and not any(fits(r,thresholds((u,d))) for r in retained):opts[u]^=1<<(d-6)
    assert all(opts)
    root=min(range(n),key=lambda u:(opts[u].bit_count(),-G[u].bit_count(),bool(opts[u]&8),u))
    return None,(opts,root,forced,min(r[1] for r in retained),max(r[1] for r in retained))


def formula(G,profile,degree,complete_blue_star=False,population_data=None,gram_pair=False,degree_range=(6,10),all_profit_caps=False,exterior_range=None,exact_profit_rows=False):
    opts,root,forced,lo,hi=profile
    if gram_pair:
        assert population_data
        order=[root,root^1]+[u for u in range(len(G)) if u//2!=root//2]
        inv={v:i for i,v in enumerate(order)}
        G=[sum(1<<i for i,v in enumerate(order) if G[w]>>v&1) for w in order]
        opts=[opts[w] for w in order];root=0;forced=[tuple(sorted(inv[v] for v in t)) for t in forced]
    st=lib['lib']['State'](33);n=len(G);size=n//2;far=n+1
    assert degree_range[0]<=degree<=degree_range[1]
    ranges=[(size,size)]+[(max(degree_range[0],min(d for d in range(6,11) if w>>(d-6)&1)),min(degree_range[1],max(d for d in range(6,11) if w>>(d-6)&1))) for w in opts]+[exterior_range or degree_range]*(32-n)
    ranges[root+1]=(degree,degree)
    for k in range(size):st.block((0,2*k+1,2*k+2),1)
    for v in range(far,33):st.paint(0,v,0)
    for u,v in combinations(range(n),2):st.paint(u+1,v+1,int(G[u]>>v&1))
    for t in forced:st.block(tuple(x+1 for x in t),0)
    near=[v for v in range(n) if v//2!=root//2 and G[root]>>v&1]
    for k,v in enumerate(near):st.block((1+root,1+v,far+k),1)
    start=far+len(near);end=start+2*(degree-1-len(near));assert end<=33 and start<=end
    for k in range(start,end,2):st.block((1+root,k,k+1),1)
    for k in range(end,33):st.paint(1+root,k,0)
    if complete_blue_star:
        assert lo==hi==len(forced)
        mixed={u for t in forced if root in t for u in t if u!=root}
        blue=[u for u in range(n) if u!=root and not G[root]>>u&1 and u not in mixed]
        stop=end+len(blue)
        if stop>33 or (33-stop)%2:raise lib['lib']['Impossible']('unpaired exterior blue mates at the leaf')
        for k,u in enumerate(blue):st.block((1+root,1+u,end+k),0)
        for k in range(stop,33,2):st.block((1+root,k,k+1),0)
    else:
        g=tuple(sum(1<<j for j,y in enumerate(near) if G[v]>>y&1) for v in near)
        edges=mark['edge_labels'](g)[0]
        if len(edges)>33-end:raise lib['lib']['Impossible']('too few common exterior block mates')
        for k,(a,b) in enumerate(edges):st.block((1+near[a],1+near[b],end+k),1)
    st.propagate(ranges);lib['support'](st,ranges,lib['lib']['Impossible'])
    seed=[row[:] for row in st.g]
    options={}
    if population_data:
        populations,types=population_data;gap=size*size-sum(v.bit_count() for v in G)//2
        def choose(state,bounds,roots,selections,assignments,M,pool,clauses,thresholds,triples):
            selections=list(selections);sums=[]
            if all_profit_caps:
                assert degree_range==(7,9)
                for u in range(33):
                    pos=[];negative=[];offset=0
                    for v in range(33):
                        if u==v or state.g[0][u]>>v&1:continue
                        red=bool(state.g[1][u]>>v&1)
                        for d,collection in ((7,negative),(9,pos)):
                            if v<roots:
                                if bounds[v][0]!=d:continue
                                if red:offset+=d-8;continue
                                collection.append(M[u][v]);continue
                            if (v,d) not in assignments:continue
                            membership=assignments[v,d]
                            if red:collection.append(membership);continue
                            flag=pool.id();edge=M[u][v]
                            clauses.extend(([-flag,edge],[-flag,membership],[flag,-edge,-membership]))
                            collection.append(flag)
                    sums.append((offset-len(negative),thresholds(pos+[-v for v in negative])))
            counters={}
            for d in range(6,11):
                vals=[assignments[i,d] for i in range(1,n+1) if (i,d) in assignments]
                counters[d]=thresholds(vals),thresholds([-v for v in vals])
            values={};compositions={}
            for select,N in selections:
                D=sum((i-8)*N[i] for i in range(6,11));assert D%3==0
                if all_profit_caps:
                    for u,(offset,capacity) in enumerate(sums):
                        for d in range(7,10):
                            if u<roots and bounds[u][0]!=d or u>=roots and (u,d) not in assignments:continue
                            limits=[]
                            if d<=8:limits.append({7:10,8:11}[d]-8-(d-8)**2+D//3)
                            if d>=8:limits.append({7:10,8:11}[16-d]-8-(d-8)**2-(d-8)+2*(D//3))
                            limit=min(limits)-offset
                            if limit>=len(capacity):continue
                            clause=[-select] if u<roots else [-select,-assignments[u,d]]
                            clauses.append(clause+([-capacity[limit]] if limit>=0 else []))
                rows=set()
                for dd,h,*R in types:
                    if dd!=gap or not lo<=h<=hi or any(r+int(i==size)>N[i] for i,r in zip(range(6,11),R)):continue
                    if h-dd!=8+(size-8)**2+sum((i-8)*r for i,r in zip(range(6,11),R))-D//3:continue
                    rows.add(tuple(R))
                choices=[]
                for R in sorted(rows):
                    if R not in compositions:
                        flag=pool.id();compositions[R]=flag
                        for d,number in enumerate(R,6):
                            k=number-int(roots==2 and d==degree)
                            if (d,k) not in values:
                                val=pool.id();values[d,k]=val;pos,neg=counters[d]
                                if not 0<=k<=len(pos):clauses.append([-val])
                                else:
                                    if k<len(pos):clauses.append([-val,-pos[k]])
                                    if k:clauses.append([-val,-neg[len(pos)-k]])
                            clauses.append([-flag,values[d,k]])
                    choices.append(compositions[R])
                clauses.append([-select,*choices])
        options=dict(profiles=populations,profile_roots=2 if gram_pair else 1,profile_choice_callback=choose,gram=2 if gram_pair else False)
    f,M,triples=lib['host']['solve'](st,ranges,'glucose4',0,compile_only=True,maximum_codegree=8,
        codegree_roots=0,maximal_links=4,tight_four=True,clique_cuts=True,seven_cap=True,density_roots=1,
        center_sides=(size,16-size,seed,(False,False)),first_internal_bounds=(lo,hi),**options)
    if exact_profit_rows:
        from pysat.card import CardEnc,EncType
        from pysat.formula import IDPool
        assert all(i==j for i,j in ranges)
        pool=IDPool(start_from=1+max(abs(v) for cl in f for v in cl));D=sum(i-8 for i,j in ranges);assert D%3==0
        for u,(r,_) in enumerate(ranges):
            if (st.g[0][u]|st.g[1][u]).bit_count()!=32:continue
            for c in (0,1):
                s=1 if c else -1;a=r if c else 16-r;side={v for v in range(33) if st.g[c][u]>>v&1}
                assert len(side)==2*a
                want=a*a+8+(a-8)**2+s*sum(ranges[v][0]-8 for v in side)-s*(D//3)
                want-=sum(col!=c and set(t)<=side for t,col in st.blocks.items())
                terms=[v for v,(t,col) in triples.items() if col!=c and set(t)<=side]
                for v,w in combinations(sorted(side),2):
                    if st.g[c][v]>>w&1:want-=1
                    elif not st.g[1-c][v]>>w&1:terms.append(s*M[v][w])
                if not 0<=want<=len(terms):f.append([]);continue
                if terms:f.extend(CardEnc.equals(terms,bound=want,vpool=pool,encoding=EncType.seqcounter).clauses)
    return f


if __name__=='__main__':
    q=argparse.ArgumentParser(description=__doc__);q.add_argument('patterns',type=Path);q.add_argument('book',type=Path)
    q.add_argument('--replay',action='store_true');q.add_argument('--seconds',type=int,default=70)
    q.add_argument('--count',action='store_true');a=q.parse_args()
    with gzip.open(a.patterns,'rt') as inp:source=json.load(inp)
    types=json.loads((HERE/source.get('types','balanced-profit-types33.json')).read_text());atlas=proj['graph_lookup']()
    seen={};target=set()
    if a.book.exists():
        with gzip.open(a.book,'rt') as inp:
            for w,d,t in map(json.loads,inp):assert (w,d) not in seen;seen[w,d]=t
    for word,_ in source['orbits']:
        G=graph(source['mask'],word);reason,data=bounds(G,word,source['profit'],types,atlas)
        degrees=[0] if reason else [d for d in range(6,11) if data[0][data[1]]>>(d-6)&1]
        if a.count:print(word,reason or (degrees,len(data[2]),data[3:]),flush=True);continue
        for d in degrees:
            key=word,d;target.add(key)
            if key in seen and not a.replay:continue
            if reason:
                tr={'graph':reason}
                if a.replay:assert tr==seen[key]
            else:
                try:f=formula(G,data,d)
                except lib['lib']['Impossible'] as exc:
                    tr=str(exc)
                    if a.replay:assert tr==seen[key]
                else:
                    if a.replay:check['check'](f,seen[key]);continue
                    with check['Solver'](name='glucose4',bootstrap_with=f,with_proof=True) as sat:
                        timer=Timer(a.seconds,sat.interrupt);timer.start()
                        try:ok=sat.solve_limited(expect_interrupt=True)
                        finally:timer.cancel();timer.join()
                        if ok is not False:print(word,d,'unresolved',flush=True);continue
                        tr=[]
                        for line in sat.get_proof() or []:
                            if not line.startswith('d '):tr.append(line)
                            if line=='0':break
                        if not tr or tr[-1]!='0':tr.append('0')
                    check['check'](f,tr)
            if not a.replay:
                with gzip.open(a.book,'at') as out:out.write(json.dumps([word,d,tr],separators=(',',':'))+'\n')
            print(word,d,'direct' if not isinstance(tr,list) else len(tr),flush=True)
    if a.replay:assert set(seen)==target
