"""Incidence bounds on exterior color signatures at an internal monochromatic clique."""
from collections import Counter
from itertools import combinations


def constraints(adj, orbit, bound, with_center=True):
    n = len(adj)
    records = []
    limits = {}
    for size, cap in ((3, 5), (4, 2), (5, 0)):
        for clique in combinations(range(n), size):
            color = (adj[clique[0]] >> clique[1]) & 1
            if any((adj[a] >> b) & 1 != color for a, b in combinations(clique, 2)):
                continue
            mask = sum(1 << a for a in clique)
            known = Counter()
            for z in range(n):
                if z not in clique:
                    known[(adj[z] if color else ~adj[z]) & mask] += 1
            if with_center:known[mask if color else 0] += 1
            signatures = {}
            def register(signature, label, lower, upper, sign):
                key = ("clique", color, orbit(clique), label)
                if key not in limits:
                    limits[key] = [lower, upper]
                else:
                    for i, value in enumerate((lower, upper)):
                        if value is not None:
                            limits[key][i] += value
                signatures.setdefault(signature, []).append((key, sign))
                return key
            register(mask, ("common",), None, cap-known[mask], 1)
            for x in clique:
                bit = 1 << x
                # Each common neighbor uses a different mate on a block
                # through x. That mate sees exactly x in the clique color.
                key = register(bit, ("single", orbit((x,))), known[mask]-known[bit], None, 1)
                signatures.setdefault(mask, []).append((key, -1))
            if size >= 4 or known[mask]:
                for a, b in combinations(clique, 2):
                    sig = (1 << a) | (1 << b)
                    register(sig, ("pair", orbit((a,b))), 1-known[sig], None, 1)
            records.append((color, mask, signatures))
    for key, (lower, upper) in limits.items():
        bound(key, lower, upper)
    return records


def column(records, red, terms):
    for color, mask, signatures in records:
        signature = (red if color else ~red) & mask
        for key, value in signatures.get(signature, ()):
            terms[key] = terms.get(key, 0) + value
