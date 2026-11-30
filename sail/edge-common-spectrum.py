"""Induced subgraphs in an edge's own-color common neighborhood, excluding its block mate."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb


def vertices(mask):
    while mask:
        bit=mask&-mask
        yield bit.bit_length()-1
        mask-=bit


def induced(graph,indices):
    return tuple(sum(1<<j for j,w in enumerate(indices) if graph[v]>>w&1) for v in indices)


@lru_cache(maxsize=120000)
def canonical(graph):
    def refine(cells):
        while True:
            fresh=[]
            masks=[sum(1<<v for v in cell) for cell in cells]
            for cell in cells:
                classes={}
                for v in cell:
                    key=tuple((graph[v]&mask).bit_count() for mask in masks)
                    classes.setdefault(key,[]).append(v)
                fresh.extend(classes[key] for key in sorted(classes))
            if len(cells)==len(fresh):
                return fresh
            cells=fresh
    def visit(cells):
        cells=refine(cells)
        for i,cell in enumerate(cells):
            if len(cell)>1:
                return min(visit(cells[:i]+[[v],[u for u in cell if u!=v]]+cells[i+1:])
                           for v in cell)
        return induced(graph,[cell[0] for cell in cells])
    return visit([list(range(len(graph)))]) if graph else ()


def valid(graph):
    n=len(graph)
    full=(1<<n)-1
    for v,neighbors in enumerate(graph):
        degree=neighbors.bit_count()
        if degree>4:
            return False
        sizes=[(graph[w]&neighbors).bit_count() for w in vertices(neighbors)]
        if any(s>1 for s in sizes) or degree==4 and min(sizes)<1:
            return False
        for u in vertices((full^((1<<(v+1))-1))&~neighbors):
            # The triangle consisting of u,v and the block mate has blue
            # common neighbors at every point of this blue intersection.
            common=full&~(graph[u]|neighbors|(1<<u)|(1<<v))
            size=common.bit_count()
            if size>4:
                return False
            for x in vertices(common):
                blue_degree=size-1-(graph[x]&common).bit_count()
                if blue_degree>1 or size==4 and blue_degree!=1:
                    return False
    return True


@lru_cache(maxsize=1)
def shapes():
    all_graphs=[()]
    layer=[()]
    for n in range(9):
        next_layer=set()
        for graph in layer:
            for neighbors in range(1<<n):
                if neighbors.bit_count()>4:
                    continue
                bigger=tuple(row|((neighbors>>v&1)<<n) for v,row in enumerate(graph))+(neighbors,)
                if valid(bigger):
                    next_layer.add(canonical(bigger))
        layer=sorted(next_layer)
        all_graphs.extend(layer)
    return tuple(all_graphs)


def matching_cover(graph,limit):
    edges=[(a,b) for a in range(len(graph)) for b in range(a+1,len(graph)) if graph[a]>>b&1]
    conflict=[set() for _ in edges]
    for i,(a,b) in enumerate(edges):
        for j,(c,d) in enumerate(edges[:i]):
            if len({a,b,c,d})<4 or ((graph[a]&graph[b])&((1<<c)|(1<<d))
                                    or (graph[c]&graph[d])&((1<<a)|(1<<b))):
                conflict[i].add(j)
                conflict[j].add(i)
    if not edges:
        return True
    colors={}
    def extend():
        if len(colors)==len(edges):
            return True
        available=[i for i in range(len(edges)) if i not in colors]
        seen={i:{colors[j] for j in conflict[i] if j in colors} for i in available}
        i=max(available,key=lambda j:(len(seen[j]),len(conflict[j])))
        for color in range(min(limit,1+len(set(colors.values())))):
            if color not in seen[i]:
                colors[i]=color
                if extend():
                    return True
                del colors[i]
        return False
    return extend()


def triangle_completion_cover(graph):
    m=len(graph)
    for triangle in combinations(range(m),3):
        a,b,c=triangle
        sign=(graph[a]>>b)&1
        if (graph[a]>>c)&1!=sign or (graph[b]>>c)&1!=sign:
            continue
        opposite=[v for v in range(m) if v not in triangle and
                  all((graph[t]>>v)&1!=sign for t in triangle)]
        internal=[v for v in range(m) if v not in triangle and
                  all((graph[t]>>v)&1==sign for t in triangle)]
        part=induced(graph,opposite)
        if sign:
            part=tuple(((1<<len(part))-1)^(1<<i)^row for i,row in enumerate(part))
        # The red root endpoints are already common neighbors of a red
        # triangle; the blue observer z is common to a blue triangle.
        # None can complete an opposite-color pair here. For sign=red, z
        # would yield a sail centered at a triangle point. Actual internal
        # vertices cannot complete any internal pair, either.
        remaining=4-(2 if sign else 1)-len(internal)
        if not matching_cover(part,remaining):
            return False
    return True


@lru_cache(maxsize=2)
def order_shapes(n):
    return tuple(g for g in shapes() if matching_cover(g,n-3-3*len(g)) and triangle_completion_cover(g))


@lru_cache(maxsize=12000)
def features(graph):
    return Counter(canonical(induced(graph,indices)) for size in range(min(4,len(graph))+1)
                   for indices in combinations(range(len(graph)),size))


def observed_features(child,g,m):
    count=Counter()
    for a,b in child.pairs:
        sign=(g>>child.pair_index[a,b])&1
        def own(u,v):
            return ((g>>child.pair_index[tuple(sorted((u,v)))])&1)==sign
        subset=[v for v in range(6) if v not in (a,b) and own(a,v) and own(b,v)
                and not m>>child.triple_index[tuple(sorted((a,b,v)))]&1]
        graph=tuple(sum(1<<j for j,w in enumerate(subset) if w!=v and own(v,w)) for v in subset)
        if not valid(graph) or any(m>>child.triple_index[t]&1 for t in combinations(subset,3)):
            return None
        count.update(features(graph))
    return count


def extend(n,child,patterns,mapping,M,rhs,upper,mats,pair_cap=None,shape_cover=None):
    import numpy as np
    from scipy.sparse import coo_matrix,hstack,vstack
    graphs=[g for g in order_shapes(n) if pair_cap is None or len(g)<pair_cap]
    if shape_cover is not None:
        import json
        from pathlib import Path
        assert n==33 and pair_cap==8
        cover=json.loads(Path(shape_cover).read_text())
        live={tuple(g) for g in cover["possible"]}
        moderate={tuple(g) for g in cover["moderate"]}
        assert moderate<=live and live<={g for g in graphs if len(g)==7}
        graphs=[g for g in graphs if len(g)!=7 or g in live]
    latent=[features(g) for g in graphs]
    observed=[observed_features(child,g,m) for g,m in patterns]
    keys=sorted(set().union(*(set(row) for row in latent)))
    assert all(row is None or set(row)<=set(keys) for row in observed)
    a=coo_matrix(np.array([[comb(n-2,len(key))*(r[key] if r is not None else 0)
                           for r in observed] for key in keys],dtype=np.int64))
    bad=coo_matrix([[int(row is None) for row in observed]])
    if mapping is not None:
        a=(a@mapping).tocsr()
        assert all(a.data%2==0)
        a.data//=2
        bad=bad@mapping
    b=coo_matrix(np.array([[-15*comb(4,len(key))*r[key] for r in latent]
                            for key in keys],dtype=np.int64))
    original=a.shape[1]
    extra=len(latent)
    def zeros(r,c):
        return coo_matrix((r,c),dtype=np.int64)
    def pad(mat):
        return hstack([mat,zeros(mat.shape[0],extra)],format="csr")
    gap=M.shape[1]-original
    M=vstack([pad(M),hstack([a,zeros(a.shape[0],gap),b]),
              hstack([bad,zeros(1,gap+extra)])],format="csc")
    rhs=np.r_[rhs,np.zeros(len(keys)+1)]
    upper=pad(upper) if upper is not None else None
    if shape_cover is not None:
        # E(k)-7 = 6 sum(delta^2)/528; at most 20 edges per degree-10
        # endpoint can contribute eight, so moderate eight-edges have
        # mass at least (E(k)-7)/6. Nonbalance also gives sum(delta^2)>=2.
        row=hstack([zeros(1,original+gap),coo_matrix([[len(g)-6-6*int(g in moderate) for g in graphs]])])
        imbalance=hstack([zeros(1,original+gap),coo_matrix([[12-528*(len(g)-6) for g in graphs]])])
        upper=vstack([upper,row,imbalance],format="csr")
    return M,rhs,upper,[(d,pad(mat)) for d,mat in mats]


def positive_control():
    import json
    from pathlib import Path
    blocks=json.loads((Path(__file__).parent/"nine-certificates/n27-r3-b0000-f0/blocks.json").read_text())
    design={}
    for t,sign in blocks:
        for a,b in combinations(t,2):
            design[a,b]=(sign,next(v for v in t if v not in (a,b)))
    assert len(design)==351
    allowed=set(order_shapes(27))
    histogram=Counter()
    for (a,b),(sign,z) in design.items():
        def info(x,y): return design[tuple(sorted((x,y)))]
        same=[v for v in range(27) if v not in (z,a,b) and info(a,v)[0]==sign and info(b,v)[0]==sign]
        graph=tuple(sum(1<<j for j,v in enumerate(same) if u!=v and info(u,v)[0]==sign) for u in same)
        assert canonical(graph) in allowed
        opposite=[v for v in range(27) if v not in (a,b) and info(a,v)[0]!=sign and info(b,v)[0]!=sign]
        for u,v in combinations(same,2):
            edge_color,mate=info(u,v)
            assert mate not in same
            if edge_color==sign: assert mate in opposite
        histogram[len(same)+1]+=1
    print("order-27 control: codegrees",sorted(histogram.items()),flush=True)


if __name__=="__main__":
    import sys
    if "--control" in sys.argv:
        positive_control()
    for n in (31,33):
        print(n,sorted(Counter(map(len,order_shapes(n))).items()),flush=True)
