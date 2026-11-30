"""Resolve all pairs within the exterior by their adjacency to one or two named leaves."""
from collections import Counter
from itertools import combinations_with_replacement, product
from math import comb


class LandmarkPairs:
    def __init__(self, adj, allowed, outside, marks, declare, add):
        assert 1 <= len(marks) <= 2 and len(set(marks)) == len(marks)
        self.marks = tuple(marks)
        self.outside = outside
        self.n = len(adj)
        self.types = range(1 << len(marks))
        self.pairs = list(combinations_with_replacement(self.types, 2))
        declare(("landmarkSelector",), 1, 1)
        for i in self.types:
            for name in ("count","centerMatching","redIncidence","blueIncidence"):
                declare((name,i), 0, 0)
        for i,j in self.pairs:
            declare(("exteriorPair",i,j),0,0)
        # A selector describes a genuine integer distribution of exterior
        # signatures, so its pair multiplicities are the exact binomials.
        degrees=[[d for d in range(5,11) if allowed[x]>>(d-5)&1] for x in marks]
        for ds in product(*degrees):
            sizes=[2*d-1-adj[x].bit_count() for d,x in zip(ds,marks)]
            if not all(0<=k<=outside for k in sizes):continue
            if len(marks)==1:totals=[(outside-sizes[0],sizes[0])]
            else:
                a,b=sizes
                totals=[(outside-a-b+h,a-h,b-h,h) for h in range(max(0,a+b-outside),min(a,b)+1)]
            for counts in totals:
                terms={("landmarkSelector",):1}
                for i,k in enumerate(counts):terms["count",i]=-k
                for i,j in self.pairs:
                    terms["exteriorPair",i,j]=-(comb(counts[i],2) if i==j else counts[i]*counts[j])
                add(terms)
        # Blue pairs within the exterior belong to a block at the center
        # or at a leaf. Red pairs belong to a block at a leaf or entirely outside.
        for i,j in self.pairs:
            terms=Counter()
            self.edge(terms,0,i,j,1)
            for v in (i,j):terms["centerMatching",v]+=1
            add(terms)
        for i,j,k in combinations_with_replacement(self.types,3):
            if i&j&k:continue
            terms=Counter()
            for a,b in ((i,j),(i,k),(j,k)):self.edge(terms,1,a,b,1)
            add(terms)

    def tag(self, red):
        return sum(((red>>x)&1)<<i for i,x in enumerate(self.marks))

    def exterior(self,terms,mask,d):
        i=self.tag(mask)
        terms["count",i]=1;terms["centerMatching",i]=-1
        nr=2*d-mask.bit_count()
        terms["redIncidence",i]=-nr
        terms["blueIncidence",i]=-(self.outside-1-nr)

    def edge(self,terms,color,a,b,amount):
        i,j=sorted((a,b));key=("exteriorPair",i,j)
        terms[key]=terms.get(key,0)+amount
        name="redIncidence" if color else "blueIncidence"
        for v in (i,j):terms[name,v]=terms.get((name,v),0)+amount
