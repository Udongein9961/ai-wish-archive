"""Enumerate all residual red stars at three universal vertices of a dense six-point core."""
import argparse
from collections import Counter
from itertools import permutations


def component_catalog(capacity):
    catalog=[]
    for length in range(1,capacity):
        words=set()
        for a,b,c in permutations(range(3)):
            w=tuple((a,b,c)[i%3] for i in range(length))
            words.add(min(w,w[::-1]))
        for w in sorted(words):
            catalog.append(("path",w))
    for length in range(3,capacity+1,3):
        catalog.append(("cycle",tuple(range(3))*(length//3)))
    catalog.append(("star",(0,1,2)))
    return sorted(catalog,key=lambda obj:(len(obj[1]),obj))


def realize(component):
    shape,word=component
    if shape=="star":
        return [(c,0,c+1) for c in word],4
    if shape=="cycle":
        return [(c,i,(i+1)%len(word)) for i,c in enumerate(word)],len(word)
    return [(c,i,i+1) for i,c in enumerate(word)],len(word)+1


def cases(n,links):
    capacity=n-6-(10+links)
    catalog=component_catalog(capacity)
    cost=[realize(t)[1] for t in catalog]
    loads=[tuple(t[1].count(i) for i in range(3)) for t in catalog]
    images=[]
    for p in permutations(range(3)):
        def image(t):
            shape,w=t
            if shape!="path":
                return t
            mapped=tuple(p[x] for x in w)
            return shape,min(mapped,mapped[::-1])
        images.append([catalog.index(image(t)) for t in catalog])
    def visit(first,used,stars,load,labels):
        if (any(load) if n==31 else min(load)>=1):
            if all(labels<=tuple(sorted(p[j] for j in labels)) for p in images):
                yield tuple(catalog[j] for j in labels)
        for j in range(first,len(catalog)):
            size=used+cost[j]
            if size>capacity:
                continue
            next_stars=stars+int(catalog[j][0]=="star")
            # There are already three common red neighbors of the root triangle.
            if next_stars>2:
                continue
            nxt=tuple(a+b for a,b in zip(load,loads[j]))
            if max(nxt)>5:
                continue
            yield from visit(j,size,next_stars,nxt,labels+(j,))
    yield from visit(0,0,0,(0,0,0),())


def marked_edges(case):
    at=0
    result=[[] for _ in range(3)]
    for component in case:
        edges,size=realize(component)
        for c,x,y in edges:
            result[c].append((at+x,at+y))
        at+=size
    return result,at


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("n",type=int,choices=(31,33))
    p.add_argument("links",type=int,nargs="+",choices=(3,4,5))
    args=p.parse_args()
    for links in args.links:
        counts=Counter()
        for case in cases(args.n,links):
            edges,used=marked_edges(case)
            counts[tuple(sorted(map(len,edges)))]+=1
        print(args.n,links,sum(counts.values()),"orbits, grouped by maximum number of extra blocks",
              sorted((k,sum(v for t,v in counts.items() if max(t)==k))
                     for k in {max(t) for t in counts}),flush=True)
