"""Independent labeled partial-matching enumeration for the three roots and five-cycle."""
from itertools import combinations, permutations, product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
original = runpy.run_path(str(HERE / "common-five-cycle.py"))


def configurations(size):
    universe = range(size)
    pairs = list(combinations(universe, 2))
    matchings = [()]
    for k in range(1, size // 2 + 1):
        for edges in combinations(pairs, k):
            if len({u for edge in edges for u in edge}) == 2*k:
                matchings.append(edges)
    for roots in product(matchings, repeat=3):
        covered = [{x for e in matching for x in e} for matching in roots]
        if set.intersection(*covered):
            continue
        for i, j in permutations(range(3), 2):
            if len(covered[i] & covered[j]) > min(len(roots[i]), len(roots[j])):
                break
            if any(set(e) <= covered[j] for e in roots[i]):
                break
        else:
            yield roots


def canonical(roots, size):
    best = None
    for p in permutations(range(size)):
        candidate = tuple(sorted(tuple(sorted(tuple(sorted((p[a],p[b]))) for a,b in matching))
                                 for matching in roots))
        if best is None or candidate < best:
            best = candidate
    return best


for coincidences in range(3):
    size = 2 + coincidences
    labeled = list(configurations(size))
    independent = {canonical(graph,size) for graph in labeled}
    listed = set()
    for signature,degrees,edges in original["cases"](33,coincidences):
        roots = [tuple((u,v) for r,u,v in edges if r == i) for i in range(3)]
        assert all(signature[u] == sum(1<<i for i in range(3)
                                       if any(u in e for e in roots[i])) for u in range(size))
        assert degrees == tuple(7+len(m) for m in roots)
        listed.add(canonical(roots,size))
    assert independent == listed
    print(coincidences, len(labeled), len(independent), flush=True)
