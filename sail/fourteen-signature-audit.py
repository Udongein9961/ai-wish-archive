"""Independent checks of the eight-pair orbit cover, eight-triangle threshold and two marked types."""
from collections import Counter
from itertools import combinations, permutations, product
from math import factorial
from pathlib import Path
import json

HERE = Path(__file__).parent
PAIR = list(combinations(range(1, 8), 2))
TRIPLES = list(combinations(range(8), 3))


def canonical(mask):
    # Switching leaves the parity of the three signs on each triangle invariant.
    # After normalizing signs at vertex zero, the triangles at zero recover the mask.
    bits = {edge: mask >> j & 1 for j, edge in enumerate(PAIR)}
    triples = {t for t in TRIPLES if sum(bits.get(p, 0) for p in combinations(t, 2)) % 2}
    grouped = {}
    for x in range(8):
        incident = sorted(sum(x in t and y in t for t in triples) for y in range(8) if x != y)
        grouped.setdefault(tuple(incident), []).append(x)
    buckets = [grouped[k] for k in sorted(grouped)]
    best, count = None, 0
    for orders in product(*(permutations(bucket) for bucket in buckets)):
        order = tuple(x for group in orders for x in group)
        rank = {x: j for j, x in enumerate(order)}
        code = tuple(sorted(tuple(sorted(rank[x] for x in t)) for t in triples))
        if best is None or code < best:
            best, count = code, 1
        elif code == best:
            count += 1
    return best, factorial(8)//count


def marked(mask, removed=()):
    bits = {edge: mask >> j & 1 for j, edge in enumerate(PAIR)}
    deleted = set(map(tuple, removed))
    return {p for p in combinations(range(16), 2) if p not in deleted and
            (p[0]//2 == p[1]//2 or (p[0]%2 ^ p[1]%2) == bits.get((p[0]//2, p[1]//2), 0))}


def permits_eight(mask):
    forced = set(combinations(range(16), 2)) - marked(mask)
    candidates = []
    for t in combinations(range(16), 3):
        edges = frozenset(combinations(t, 2))
        if edges <= forced and not any(all(tuple(sorted((v, x))) in forced for x in t)
                                       for v in range(16) if v not in t):
            candidates.append(edges)
    # Branch on one available triangle and use the simple union-of-edges bound.
    def pack(eligible, need):
        if need == 0:
            return True
        while len(eligible) >= need:
            if len(set().union(*eligible)) < 3*need:
                return False
            first, *rest = eligible
            if pack([t for t in rest if t.isdisjoint(first)], need-1):
                return True
            eligible = rest
        return False
    return pack(candidates, 8)


def isomorphic(source, target):
    def graph(edges):
        adj = [set() for _ in range(16)]
        for a,b in edges:
            adj[a].add(b)
            adj[b].add(a)
        return adj
    left,right = graph(source),graph(target)
    options=[]
    for i in range(8):
        options.append([(2*j+s,2*j+1-s) for j in range(8) for s in range(2)
                        if len(left[2*i]) == len(right[2*j+s]) and
                        len(left[2*i+1]) == len(right[2*j+1-s])])
    order=sorted(range(8),key=lambda i:len(options[i]))
    def extend(at,mapping,used):
        if at==8:
            return True
        i=order[at]
        for a,b in options[i]:
            if a//2 in used:
                continue
            extra={2*i:a,2*i+1:b}
            if all((x in left[y])==(u in right[v])
                   for x,u in extra.items() for y,v in mapping.items()):
                if extend(at+1,mapping|extra,used|{a//2}):
                    return True
        return False
    return extend(0,{},set())


def main():
    source=json.loads((HERE/"neighborhood-orbits-31.json").read_text())["8"]
    computed={}
    eligible=[]
    for mask,size in source:
        key,mass=canonical(mask)
        assert key not in computed and mass==size
        computed[key]=mass
        if permits_eight(mask):
            eligible.append(mask)
    assert len(computed)==243 and sum(computed.values())==2**21
    maxima=json.loads((HERE/"neighborhood-zero-blocks.json").read_text())["8"]
    assert set(eligible)=={int(m) for m,k in maxima.items() if k>=8} and len(eligible)==76
    print("243 distinct classes, total orbit mass",sum(computed.values()),"eligible",len(eligible))
    reps=[marked(m,ds) for m,ds in json.loads((HERE/"center-all13-types.json").read_text())["types"]["8"]]
    tally=Counter()
    for d in range(8,17):
        table=json.loads((HERE/f"center-masks13-{d}.json").read_text())
        for m,row in table.items():
            for ds in row["deletions"]:
                assert len(set(map(tuple,ds)))==d and int(m) in eligible
                graph=marked(int(m),ds)
                assert sum(all(e in graph for e in combinations(q,2)) for q in combinations(range(16),4))==6
                matches=[i for i,rep in enumerate(reps) if isomorphic(graph,rep)]
                assert d==8 and len(matches)==1
                tally[matches[0]]+=1
    assert sum(tally.values())==36 and len(tally)==2
    print("eight-deletion records by actual marked graph isomorphism",dict(tally))


if __name__=="__main__":
    main()
