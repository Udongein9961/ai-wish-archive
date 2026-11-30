"""Compile possible endpoint rows, including their actual red and blue link matchings."""
from functools import lru_cache
from itertools import combinations


def bits(mask):
    while mask:
        v=mask&-mask;mask-=v;yield v.bit_length()-1


def tip_rows(state,bounds,x,roots,triples,maximum):
    n=state.n;t=(n-1)//2;full=state.all^(1<<x)
    unknown=tuple(bits(full&~(state.g[0][x]|state.g[1][x])))
    through=[{} for _ in range(2)]
    for tri,c in (*state.blocks.items(),*triples.values()):
        if x not in tri:continue
        a,b=(v for v in tri if v!=x)
        through[c][a]=through[c].get(a,0)|1<<b;through[c][b]=through[c].get(b,0)|1<<a
    @lru_cache(maxsize=80000)
    def matching(c,mask,shared=0):
        if not mask:return True
        best=0;size=n+1
        for y in bits(mask):
            choices=through[c].get(y,0)&mask
            if shared>>y&1:choices&=~shared
            m=choices.bit_count()
            if m==0:return False
            if m<size:best,first,size=choices,y,m
            if size==1:break
        rest=mask^(1<<first)
        return any(matching(c,rest^(1<<z),shared&rest&~(1<<z)) for z in bits(best))
    masks=[[],[]]
    for tri,c in state.blocks.items():
        if x not in tri:masks[c].append(sum(1<<v for v in tri))
    rows=[]
    for degree in range(bounds[x][0],bounds[x][1]+1):
        choose=2*degree-state.g[1][x].bit_count()
        if not 0<=choose<=len(unknown):continue
        for ls in combinations(range(len(unknown)),choose):
            red=state.g[1][x]|sum(1<<unknown[j] for j in ls);colors=(full^red,red)
            if any(mask&colors[c]==mask for c in (0,1) for mask in masks[c]):continue
            if any((colors[c]&state.g[c][u]).bit_count()>min(maximum,degree if c else t-degree,bounds[u][0] if c else t-bounds[u][0])
                   for u in roots for c in (0,1) if state.g[c][x]>>u&1):continue
            if all(matching(c,colors[c]) for c in (0,1)):
                rows.append((sum(1<<j for j in ls),degree,colors))
    return unknown,rows,matching


def row_support(state,bounds,roots,edges,triples,pool,formula,x=4,y=5,maximum=9):
    n=state.n;t=(n-1)//2
    assert x not in roots and y not in roots and all(bounds[u][0]==bounds[u][1] for u in roots)
    c=next((k for k in (0,1) if state.g[k][x]>>y&1),None)
    assert c is not None
    ux,rx,mx=tip_rows(state,bounds,x,roots,triples,maximum)
    uy,ry,my=tip_rows(state,bounds,y,roots,triples,maximum)
    # 0 and -1 are constants; all generated variables are positive.
    true=-1;false=0;nodes={}
    def build(mapping,variables):
        cur=mapping
        for j in range(len(variables)-1,-1,-1):
            nextrow={};v=variables[j];bit=1<<j
            for prefix in sorted({word&~bit for word in cur}):
                a,b=cur.get(prefix,false),cur.get(prefix|bit,false)
                if a==b:value=a
                else:
                    key=(v,a,b)
                    if key not in nodes:
                        node=pool.id();nodes[key]=node
                        for guard,child in ((v,a),(-v,b)):
                            if child!=true:formula.append([-node,guard,*([child] if child else [])])
                    value=nodes[key]
                if value!=false:nextrow[prefix]=value
            cur=nextrow
        return cur.get(0,false)
    vx=[edges[x][z] for z in ux];vy=[edges[y][z] for z in uy]
    def require(v):
        if v==false:formula.append([])
        elif v!=true:formula.append([v])
    work=len(rx)*len(ry);total=None
    if work>180000:
        require(build({m:true for m,d,r in rx},vx));require(build({m:true for m,d,r in ry},vy))
    else:
        mate=next((next(iter(set(tri)-{x,y})) for tri,col in state.blocks.items() if x in tri and y in tri),None)
        rejected=state.g[c][mate] if mate is not None else 0
        row={};total=0;cache={}
        for word,a,r in rx:
            accepted=[]
            for w,b,s in ry:
                shared=r[c]&s[c]
                if shared&rejected or shared.bit_count()>min(maximum,a if c else t-a,b if c else t-b):continue
                if work<=17000 and not (mx(c,r[c],shared) and my(c,s[c],shared)):continue
                accepted.append(w)
            if accepted:
                key=tuple(accepted)
                if key not in cache:cache[key]=build({w:true for w in accepted},vy)
                row[word]=cache[key];total+=len(accepted)
        require(build(row,vx))
    return len(rx),len(ry),total,len(nodes)
