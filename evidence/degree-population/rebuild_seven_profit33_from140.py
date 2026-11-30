"""Regenerate order-33 seven-side root rows from the block-count population bound."""

import argparse
from collections import Counter
from functools import lru_cache
import gzip
from itertools import combinations, product
import json
from pathlib import Path
import runpy

from seven_pair_catalog import MATES, actions, orbit, template_edges, templates


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[1] / "sail"
DEGREES = range(5, 11)
EDGES = tuple(combinations(range(14), 2))
EDGE_MASKS = {e: 1 << i for i, e in enumerate(EDGES)}
OPTIMUM = runpy.run_path(str(SAIL / "neighborhood-zero-blocks.py"))["optimum"]


def local_diagrams():
    diagrams = []
    for sign, _ in templates():
        file = HERE / f"seven-profit10-unrestricted-{sign}.json.gz"
        with gzip.open(file, "rt", encoding="ascii") as source:
            cases, _ = json.load(source)
        maps = tuple(actions(sign, template_edges(sign)))
        diagrams.extend((sign, min(orbit(word, maps))) for word, _ in cases)
    if len(diagrams) != len(set(diagrams)) or len(diagrams) != 111:
        raise ValueError("Incorrect orbit coverage")
    historical = json.loads((SAIL / "seven-profit10-all33.json").read_text())["graphs"]
    order = [(sign, word) for sign, word, *_ in historical]
    if len(order) != len(diagrams) or set(order) != set(diagrams):
        raise ValueError("The historical indexing is not the regenerated catalog")
    for sign, word, red, *_ in historical:
        edges = MATES | {edge for i, edge in enumerate(template_edges(sign)) if not word >> i & 1}
        actual = [0] * 14
        for x, y in edges:
            actual[x] |= 1 << y
            actual[y] |= 1 << x
        if actual != red:
            raise ValueError((sign, word, "Incorrect catalog adjacency"))
    return historical


def blue_packing_cap(red):
    points = range(len(red))
    edge_masks = EDGE_MASKS if len(red) == 14 else {e: 1 << i for i, e in enumerate(combinations(points, 2))}
    eligible = []
    for triple in combinations(points, 3):
        pairs = tuple(combinations(triple, 2))
        if any(red[x] >> y & 1 for x, y in pairs):
            continue
        mask = sum(1 << x for x in triple)
        if all(red[x] & mask for x in points if not mask >> x & 1):
            eligible.append(sum(edge_masks[e] for e in pairs))
    return OPTIMUM(eligible)


def compositions(bounds, total):
    if not bounds:
        if total == 0:
            yield ()
        return
    for first in range(max(0, total - sum(bounds[1:])), min(bounds[0], total) + 1):
        for rest in compositions(bounds[1:], total - first):
            yield (first, *rest)


def degree_rows(pops, minimum_profit, maximum_profit):
    oriented = set()
    for profile in pops:
        for flip in (False, True):
            row = {16 - int(k) if flip else int(k): n for k, n in profile.items()}
            if not set(row) <= set(DEGREES) or sum(row.values()) != 33:
                raise ValueError("Unexpected degree support")
            oriented.add(tuple(row.get(k, 0) for k in DEGREES))
    tables = [[] for _ in range(7)]
    for pop in sorted(oriented):
        if pop[2] == 0:
            continue
        delta = sum((k - 8) * n for k, n in zip(DEGREES, pop))
        if delta % 3:
            raise ValueError("Nonintegral global block count")
        free = tuple(n - (k == 7) for k, n in zip(DEGREES, pop))
        for leaves in compositions(free, 14):
            a = sum((k - 8) * n for k, n in zip(DEGREES, leaves))
            exterior = tuple(p - x for p, x in zip(free, leaves))
            cap = sum(min(8, 16 - k) * n for k, n in zip(DEGREES, exterior))
            for d, rows in enumerate(tables):
                u = 9 + d + a - delta // 3
                d9 = 17 + delta - 2 * a - d
                if minimum_profit <= u - d <= maximum_profit and u <= 16 and 0 <= 2 * (81 - d9) <= cap:
                    rows.append((pop, leaves, u))
    return tables


def pair_supports(red, order=33, codegree=8):
    points = range(len(red))
    universe = (1 << len(red)) - 1
    through = (order - 1) // 2
    blue = [universe ^ (1 << x) ^ a for x, a in enumerate(red)]
    support = {}
    for x, y in combinations(points, 2):
        red_edge = red[x] >> y & 1
        own, opp = (red, blue) if red_edge else (blue, red)
        same = (own[x] & own[y]).bit_count() + red_edge
        other = (opp[x] & opp[y]).bit_count() + (1 - red_edge)
        xy = [0] * len(DEGREES)
        for a, b in product(DEGREES, repeat=2):
            s, t = (a, b) if red_edge else (through - a, through - b)
            if max(1, same, other - order + 2 * (s + t)) <= min(codegree, s, t):
                xy[a - 5] |= 1 << (b - 5)
        support[x, y] = support[y, x] = tuple(xy)
    return support


def domain_check(red, order=33, codegree=8, root_support=None):
    support = pair_supports(red, order, codegree)
    if root_support is None:
        root_support = tuple(sum(1 << (k - 5) for k in DEGREES if a.bit_count() <= k) for a in red)
    arcs = tuple(support)

    @lru_cache(None)
    def domains(leaves):
        present = sum(1 << i for i, n in enumerate(leaves) if n)
        masks = [a & present for a in root_support]
        while all(masks):
            changed = False
            for x, y in arcs:
                legal = tuple(options & ~(1 << i) if leaves[i] == 1 else options
                              for i, options in enumerate(support[x, y]))
                old = masks[x]
                masks[x] &= sum(1 << i for i, options in enumerate(legal) if options & masks[y])
                changed |= masks[x] != old
            if not changed:
                # Hall's condition with one slot for each vertex of each degree.
                for subset in range(1, 1 << len(DEGREES)):
                    capacity = sum(n for i, n in enumerate(leaves) if subset >> i & 1)
                    compulsory = sum(a & ~subset == 0 for a in masks)
                    if compulsory > capacity:
                        return None
                return tuple(masks)
        return None

    return domains


def already_allowed():
    results = []
    for shard in range(8):
        path = HERE / f"33-no-deficit-proof-{shard}-of-8.jsonl"
        results.extend(json.loads(line) for line in path.read_text().splitlines())
    keys = {tuple(sorted(p.items())) for _, p, proof in results if proof == {"retained": True}}
    balanced, extra = (("8", 33),), (("8", 18), ("9", 15))
    if len(results) != 1120 or len({i for i, _, _ in results}) != 1120 or len(keys) != 28:
        raise ValueError("Incomplete population screen at profit nine")
    if not {balanced, extra} <= keys:
        raise ValueError("The retained exceptional populations changed")
    return keys - {extra}


def run(refined, outside_target):
    pops = json.loads((HERE / "33-published-local-caps.json").read_text())["signedProfiles"]
    if refined:
        records = []
        for shard in range(4):
            path = HERE / f"33-seven-profit-10-eight-profit-11-{shard}-of-4.jsonl"
            records.extend(json.loads(line) for line in path.read_text().splitlines())
        if len(records) != len(pops) or len({i for i, _, _ in records}) != len(pops) or {
                tuple(sorted(p.items())) for _, p, _ in records} != {tuple(sorted(p.items())) for p in pops}:
            raise ValueError("Incomplete population refinement")
        pops = [p for _, p, evidence in records if evidence == {"retained": True}]
        print("populations under both profit premises", len(pops), flush=True)
    if outside_target:
        allowed = already_allowed()
        possible = {tuple(sorted(p.items())) for p in pops}
        if len(pops) != 39 or not allowed <= possible:
            raise ValueError("Unexpected populations at profit ten")
        pops = [p for p in pops if tuple(sorted(p.items())) not in allowed]
        print("populations requiring the profit-nine refinement", len(pops), flush=True)
    tables = degree_rows(pops, 10, 10 if refined else 16)
    rows = {}
    graphs = []
    tally = Counter()
    for sign, word, red, *_ in local_diagrams():
        packing_cap = blue_packing_cap(red)
        domain = domain_check(red)
        allowed = [0] * 14
        indices = []
        for row in tables[word.bit_count()]:
            _, leaves, internal = row
            if internal > packing_cap or (current := domain(leaves)) is None:
                continue
            indices.append(rows.setdefault(row, len(rows)))
            allowed = [a | b for a, b in zip(allowed, current)]
        graphs.append((sign, word, red, allowed, indices))
        tally[word.bit_count(), bool(indices)] += 1
    print("initial rows by deficit", [len(table) for table in tables])
    print("distinct hosted rows", len(rows), "graph rows", sum(len(g[-1]) for g in graphs))
    print("diagrams by deficit and row presence", sorted(tally.items()))
    scope = "from-target" if outside_target else "from-refined" if refined else "from140"
    path = HERE / f"33-seven-profit10-{scope}.json"
    path.write_text(json.dumps({"profit": 10, "rows": list(rows), "graphs": graphs}, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refined", action="store_true")
    parser.add_argument("--outside-target", action="store_true")
    args = parser.parse_args()
    if args.outside_target and not args.refined:
        parser.error("--outside-target requires --refined")
    run(args.refined, args.outside_target)
