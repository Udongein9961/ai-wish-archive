"""Project a red clique with two concealed root columns, keeping both red root stars."""
import runpy
import json
from itertools import combinations
from pathlib import Path

HERE=Path(__file__).resolve().parent
base=runpy.run_path(str(HERE/"six-seven-blue-cnf.py"))
CardEnc=base["CardEnc"];IDPool=base["IDPool"]

def formula(ms,width=4,blue_range=(6,10),hidden_blue=(9,9),cap=3,return_labels=False,extra_red=0):
    full=(1<<width)-1;singles=[1<<k for k in range(width)]
    private=[m for m in range(1<<width) if m.bit_count()==2]
    p=len(private);a=p+2*width;b=a+1;ab=b+1;start=ab+1
    free=singles+singles+[full,full,0]+ms
    labels={};cnf=base["formula"](free,width,blue_range,labels,extra_red)
    names={v:i for i,v in labels.items()}
    V=range(p+len(free));pool=IDPool(start_from=max(abs(j) for row in cnf for j in row)+1)
    def B(x,y):return names["edge",*sorted((x,y))]
    def row(c):cnf.append(c)
    def exact(ls,w):
        cnf.extend(CardEnc.equals(ls,bound=w,vpool=pool).clauses)
    for k in range(width):
        for hidden,mate,other in ((a,p+k,b),(b,p+width+k,a)):
            row([names["redroot",k,mate,hidden]]);row([B(other,mate)])
    for x,y in combinations((a,b,ab),2):row([-B(x,y)])
    for w in V:
        if w not in (a,b,ab):row([B(a,w),B(b,w),B(ab,w)])
    for h,d in zip((a,b),hidden_blue):
        ls=[B(h,y) for y in V if y!=h]
        if isinstance(d,tuple):
            cnf.extend(CardEnc.atleast(ls,bound=2*d[0],vpool=pool).clauses)
            cnf.extend(CardEnc.atmost(ls,bound=2*d[1],vpool=pool).clauses)
        else:exact(ls,2*d)
    for j,m in enumerate(ms,start):
        if m.bit_count()==cap:
            row([B(a,j)]);row([B(b,j)])
        elif m.bit_count()==cap-1:row([B(a,j),B(b,j)])
    selects={pair:[] for pair in combinations(V,2)}
    for tag,index in names.items():
        if tag[0]=="redroot":selects[tag[-2:]].append(index)
        if tag[0]=="red":
            for pair in combinations(tag[1:],2):selects[pair].append(index)
    for h in (a,b):
        for x,y in combinations(range(start,len(V)),2):
            if ms[x-start]&ms[y-start]:continue
            l=pool.id();labels[l]=("red",h,x,y)
            for pair in combinations((h,x,y),2):
                row([-l,-B(*pair)]);selects[pair].append(l)
            for w in V:
                if w not in (h,x,y):row([-l,B(h,w),B(x,w),B(y,w)])
        for x in range(start,len(V)):row([B(h,x)]+selects[h,x])
    for ls in selects.values():
        if len(ls)>1:cnf.extend(CardEnc.atmost(ls,bound=1,vpool=pool).clauses)
    return (cnf,labels) if return_labels else cnf

def control(extra_red=0):
    raw=json.loads((HERE/"nine-certificates"/"n27-r3-b0000-f0"/"blocks.json").read_text())
    blocks={tuple(sorted(t)):int(c) for t,c in raw}
    pair={p:(t,c) for t,c in blocks.items() for p in combinations(t,2)}
    def mate(x,y):return next(z for z in pair[tuple(sorted((x,y)))][0] if z not in (x,y))
    for color in (0,1):
        clique=next(q for size in (5,4) for q in combinations(range(27),size)
                    if all(pair[p][1]==color for p in combinations(q,2)))
        K=clique[:-2];a,b=clique[-2:];width=len(K)
        def sig(v):return sum(1<<j for j,k in enumerate(K) if pair[tuple(sorted((v,k)))][1]==color)
        outer=[]
        for m in range(1<<width):
            if m.bit_count()==2:outer.append(mate(*[k for j,k in enumerate(K) if m>>j&1]))
        outer += [mate(h,k) for h in (a,b) for k in K]+[a,b,mate(a,b)]
        other=sorted(set(range(27))-set(outer)-set(K));outer+=other
        deg=[sum(c!=color for t,c in blocks.items() if v in t) for v in range(27)]
        cap=max(sum(pair[tuple(sorted((k,x)))][1]==color for k in clique) for x in other)
        cnf,labels=formula(list(map(sig,other)),width,(min(deg),max(deg)),(deg[a],deg[b]),cap,True,extra_red)
        assumptions=[]
        for v,(tag,*args) in labels.items():
            if tag=="edge":yes=pair[tuple(sorted(outer[x] for x in args))][1]!=color
            else:
                t=([K[args[0]]]+[outer[x] for x in args[1:]]) if tag.endswith("root") else [outer[x] for x in args]
                yes=blocks.get(tuple(sorted(t)))==(color if tag in ("red","redroot") else 1-color)
            assumptions.append(v if yes else -v)
        with base["Solver"](name="minisat22",bootstrap_with=cnf) as s:assert s.solve(assumptions=assumptions)
        print("two hidden roots",clique,"color",color,"fixed variables",len(assumptions))

if __name__=="__main__":
    import sys
    control(int(sys.argv[1]) if len(sys.argv)>1 else 0)
