"""Six-vertex sampling from a triangle's common neighbors and three pair completers."""
from collections import Counter
from itertools import combinations
from math import comb


def features(group,adjacent):
    # Record selected common neighbors (type 0), or pair completers (type 1).
    # Only within-type edge counts are needed. Every cross edge is opposite the root.
    counts=Counter()
    for size in range(4):
        for subset in combinations(group,size):
            common=tuple(v for v,k in subset if k==0)
            third=tuple(v for v,k in subset if k==1)
            a=sum(adjacent(i,j) for i,j in combinations(common,2))
            b=sum(adjacent(i,j) for i,j in combinations(third,2))
            counts[len(common),len(third),a,b]+=1
    return counts


def core_allowed(size,matching,red_p):
    # Label the three completers by their unique opposite-colored C-neighbor.
    # All edges of C union T union P are then known. Relabeling C permutes P.
    t=range(3,3+size)
    p=range(3+size,6+size)
    red=set(combinations(range(3),2))|{(c,v) for c in range(3) for v in t}
    red.update((c,v) for c in range(3) for j,v in enumerate(p) if c!=j)
    red.update((3+2*i,4+2*i) for i in range(matching))
    red.update(list(combinations(p,2))[:red_p])
    vertices=range(size+6)
    for color in (True,False):
        def same(i,j):
            return (tuple(sorted((i,j))) in red)==color
        for k,cap in ((3,4),(4,1)):
            for subset in combinations(vertices,k):
                if all(same(i,j) for i,j in combinations(subset,2)):
                    count=sum(all(same(i,v) for i in subset) for v in vertices if v not in subset)
                    if count>cap:
                        return False
    return True


def shape_counts():
    # If no K6 minus one edge exists, the graph on the common neighbors T
    # of any monochromatic triangle is a matching in the root color. An
    # opposite K4 in T would have all three pair completers as common neighbors.
    results=[]
    for size in range(5):
        for matching in range(size//2+1):
            independence=size-matching
            if independence>3:
                continue
            # A four-point common neighborhood with one matching edge
            # gives a blue diamond. Its five distinct edge completers would
            # all see the (red) root-completer triangle in red.
            if size==4 and matching!=2:
                continue
            for red_p in range(4):
                # An opposite triangle in T has P in its own common neighborhood.
                # The opposite-color graph on those three P vertices is a matching.
                if independence>=3 and red_p<2:
                    continue
                if not core_allowed(size,matching,red_p):
                    continue
                pe=set(list(combinations(range(size,size+3),2))[:red_p])
                def same(i,j):
                    return (i<size and j<size and i%2==0 and j==i+1 and j<2*matching) or (i,j) in pe
                group=[(i,0) for i in range(size)]+[(i,1) for i in range(size,size+3)]
                results.append(features(group,same))
    return results


def extend(n,child,patterns,mapping,M,rhs,upper,mats):
    import numpy as np
    from scipy.sparse import coo_matrix, hstack, vstack
    assert child.k==6
    latent=shape_counts()
    keys=sorted(set().union(*(set(r) for r in latent)))
    observed=[]
    for g,m in patterns:
        counts=Counter()
        for ti,t in enumerate(child.triples):
            mask=child.edges[ti]
            if (m>>ti)&1 or g&mask not in (0,mask):
                continue
            core_red=bool(g&mask)
            def same(i,j):
                e=child.pair_index[tuple(sorted((i,j)))]
                return bool(g>>e&1)==core_red
            group=[]
            for v in range(6):
                if v in t:
                    continue
                if all(same(v,q) for q in t):
                    group.append((v,0))
                elif any(m>>child.triple_index[tuple(sorted((v,i,j)))]&1
                         for i,j in combinations(t,2)):
                    group.append((v,1))
            counts.update(features(group,same))
        observed.append(counts)
    keys=sorted(set(keys).union(*(set(r) for r in observed)))
    a=coo_matrix(np.array([[comb(n-3,key[0]+key[1])*r[key] for r in observed]
                           for key in keys],dtype=np.int64)).tocsr()
    if mapping is not None:
        a=(a@mapping).tocsr()
        assert all(a.data%2==0)
        a.data//=2
    b=coo_matrix(np.array([[-20*comb(3,key[0]+key[1])*r[key] for r in latent]
                            for key in keys],dtype=np.int64)).tocsr()
    extra=len(latent)
    def pad(mat):
        return hstack([mat,coo_matrix((mat.shape[0],extra))],format="csr")
    M=vstack([pad(M),hstack([a,b])],format="csc")
    rhs=np.r_[rhs,np.zeros(len(keys))]
    return M,rhs,pad(upper) if upper is not None else None,[(d,pad(mat)) for d,mat in mats]
