"""Bounded projection for a tight root of the order-33 degree profile (15,18,0)."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
import json
from pathlib import Path

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver

import target33_nine_signs as signs


LEAVES = tuple(range(18))
PAIRS = tuple(combinations(LEAVES, 2))
TRIPLES = tuple(combinations(LEAVES, 3))
ALL = (1 << 18) - 1
SIX = tuple(combinations(LEAVES, 6))
SEVEN = tuple(combinations(LEAVES, 7))


def completed(signing):
    blue = [1 << (i ^ 1) for i in LEAVES]
    potential = []
    for i, j in combinations(range(9), 2):
        crossed = bool(signing & signs.BITS.get((i, j), 0))
        for x in (0, 1):
            u, v = 2 * i + x, 2 * j + (x ^ crossed)
            potential.append((u, v))
            blue[u] |= 1 << v
            blue[v] |= 1 << u
    return blue, potential


def local_structure(signing):
    blue, possible = completed(signing)
    red = [ALL ^ (1 << i) ^ row for i, row in enumerate(blue)]
    requirements = []
    for x, y, z in TRIPLES:
        if red[x] >> y & red[x] >> z & red[y] >> z & 1:
            q = red[x] & red[y] & red[z]
            if q.bit_count() > 5:
                return None
            vertices = [v for v in LEAVES if q >> v & 1]
            if any((red[v] & q).bit_count() > 2 for v in vertices):
                return None
            if any(red[a] >> b & red[a] >> c & red[b] >> c & 1 for a, b, c in combinations(vertices, 3)):
                return None
            for four in combinations(vertices, 4):
                pairs = tuple(combinations(four, 2))
                if all(blue[a] >> b & 1 for a, b in pairs):
                    requirements.append((1, pairs))
        if blue[x] >> y & blue[x] >> z & blue[y] >> z & 1:
            q = blue[x] & blue[y] & blue[z]
            common = [v for v in LEAVES if q >> v & 1]
            core = ((x, y), (x, z), (y, z))
            for three in combinations(common, 3):
                requirements.append((1, core + tuple((a, b) for a in (x, y, z) for b in three)))
            for a, b in combinations(common, 2):
                if blue[a] >> b & 1:
                    requirements.append((1, core + tuple((v, w) for v in (x, y, z) for w in (a, b)) + ((a, b),)))
    protected = set()
    for seven in SEVEN:
        subset = sum(1 << x for x in seven)
        fixed_blue = sum((blue[x] & subset).bit_count() for x in seven) // 2
        if fixed_blue < 3:
            return None
        if fixed_blue == 3:
            protected.update((x, y) for x, y in combinations(seven, 2) if blue[x] >> y & 1)
    if any(all(blue[x] >> y & 1 == 0 for x, y in combinations(q, 2)) for q in SIX):
        return None
    return protected, requirements


def build(mask, maximum, sampled, structural, endpoints=None):
    blue, edges = completed(mask)
    pool = IDPool()
    delete = {p: pool.id() for p in edges}
    clauses = []
    picked = {}
    through = defaultdict(list)
    through_leaf = defaultdict(list)
    price = {}

    def atmost(lits, bound):
        if bound < 0:
            clauses.append([])
        elif bound < len(lits):
            encoding = EncType.cardnetwrk if len(lits) > 150 and 15 < bound < len(lits) - 15 else EncType.seqcounter
            clauses.extend(CardEnc.atmost(lits, bound=bound, vpool=pool, encoding=encoding).clauses)

    def atleast(lits, bound):
        atmost([-v for v in lits], len(lits) - bound)

    def exactly(lits, bound):
        atmost(lits, bound)
        atleast(lits, bound)

    for t in TRIPLES:
        if any(x ^ 1 == y for x, y in combinations(t, 2)):
            continue
        need = [delete[p] for p in combinations(t, 2) if p in delete]
        if len(need) > maximum - 12:
            continue
        observers = []
        for v in LEAVES:
            if v in t or v ^ 1 in t:
                continue
            observers.append([-delete[e] for w in t if (e := tuple(sorted((v, w)))) in delete])
        if not all(observers):
            continue
        flag = pool.id()
        picked[t] = flag
        price[flag] = len(need)
        clauses.extend([[-flag, e] for e in need])
        clauses.extend([[-flag, *g] for g in observers])
        for e in combinations(t, 2):
            through[e].append(flag)
        for v in t:
            through_leaf[v].append(flag)

    for flags in through.values():
        atmost(flags, 1)
    values = list(delete.values())
    chosen = list(picked.values())
    atmost(values, 12)
    atleast(values, max(9, 78 - sum(sampled)))
    zero = [v for v in chosen if price[v] == 0]
    atleast(zero, 13)

    loss = []
    for v in chosen:
        for _ in range(max(price[v] - 1, 0)):
            cost = pool.id()
            loss.append(cost)
            clauses.append([-v, cost])
    for e, d in delete.items():
        unused = pool.id()
        clauses.append([-d, *through[e], unused])
        loss.append(unused)
    atmost(loss, maximum - 13)
    atmost([*loss, *(-v for v in zero)], len(zero) - 13)

    degree_seven = [pool.id() for _ in LEAVES]
    exactly(degree_seven, 9)
    for x in LEAVES:
        deleted = [d for e, d in delete.items() if x in e]
        opposite = through_leaf[x]
        atleast(deleted, 1)
        atmost([*deleted, degree_seven[x], *(-v for v in opposite)], len(opposite))
        a_neighbors = []
        for y in LEAVES:
            if y == x or y == x ^ 1:
                continue
            e = tuple(sorted((x, y)))
            if e not in delete:
                a_neighbors.append(degree_seven[y])
                continue
            has = pool.id()
            clauses.append([-has, degree_seven[y]])
            clauses.append([-has, delete[e]])
            a_neighbors.append(has)
        upper_start = len(clauses)
        atleast(a_neighbors, 2)
        clauses[upper_start:] = [[degree_seven[x], *clause] for clause in clauses[upper_start:]]
        atmost([*deleted, *(-v for v in a_neighbors)], len(a_neighbors) + 1)
    if endpoints is not None:
        singles, pair_caps, forced = endpoints
        clauses.extend([[delete[tuple(sorted(e))]] for e in forced])

        def projected(removed, cap):
            deleted_here = [v for e, v in delete.items() if any(x in e for x in removed)]
            used_here = [v for t, v in picked.items() if any(x in t for x in removed)]
            atmost([*deleted_here, *(-v for v in used_here)], len(used_here) + cap - 13)
            atmost([v for t, v in picked.items() if not any(x in t for x in removed) and not price[v]], cap)

        for x in LEAVES:
            cap = singles[x // 2]
            atmost([v for e, v in delete.items() if x in e], 2 * (cap - 9))
            if cap <= 12:
                projected((x,), cap)
        for x, y, cap in pair_caps:
            if x // 2 != y // 2 and cap > 8:
                continue
            projected((x, y), cap)
            if x // 2 != y // 2:
                projected((x ^ 1, y ^ 1), cap)
    if structural:
        features = local_structure(mask)
        if features is None:
            return None, delete, picked, degree_seven, blue
        protected, requirements = features
        clauses.extend([[-delete[e]] for e in sorted(protected)])
        clauses.extend(sorted({tuple(sorted(delete[e] * sense for a, b in pairs
                                             if (e := tuple(sorted((a, b)))) in delete))
                               for sense, pairs in requirements}))
    return clauses, delete, picked, degree_seven, blue


def motifs(blue):
    source = [[ALL ^ (1 << x) ^ row for x, row in enumerate(blue)], blue]
    source[0].append(0)
    source[1] = [row | (1 << 18) for row in blue] + [ALL]
    for color, adj in enumerate(source):
        vertices = range(len(adj))
        for x, y, z in combinations(vertices, 3):
            t = (x, y, z)
            if not (adj[x] >> y & adj[x] >> z & adj[y] >> z & 1):
                continue
            R = adj[x] & adj[y] & adj[z]
            q = [i for i in vertices if R >> i & 1]
            core = list(combinations(t, 2))
            if len(q) > 5:
                yield color, core + [(a, b) for a in t for b in q[:6]], []
            for a in q:
                more = [b for b in q if adj[a] >> b & 1]
                if len(more) >= 3:
                    yield color, list(combinations((*t, a), 2)) + [(v, w) for v in (*t, a) for w in more[:3]], []
            for a, b, c in combinations(q, 3):
                edges = [(a, b), (a, c), (b, c)]
                if all(adj[i] >> j & 1 for i, j in edges):
                    yield color, core + [(v, w) for v in t for w in (a, b, c)] + edges, []
            for four in combinations(q, 4):
                edges = list(combinations(four, 2))
                if not any(adj[i] >> j & 1 for i, j in edges):
                    yield color, core + [(v, w) for v in t for w in four], edges
        for q in combinations(vertices, 7):
            mask = sum(1 << x for x in q)
            if sum((adj[x] & mask).bit_count() for x in q) < 38:
                continue
            facts = [(i, j) for i, j in combinations(q, 2) if adj[i] >> j & 1]
            yield color, facts[:19], []


def add_cuts(solver, blue, delete, chosen):
    actual = blue[:]
    for (a, b), d in delete.items():
        if d in chosen:
            actual[a] ^= 1 << b
            actual[b] ^= 1 << a
    cuts = set()
    for color, own, opposite in motifs(actual):
        cut = []
        for facts, c in ((own, color), (opposite, 1 - color)):
            for p in facts:
                d = delete.get(tuple(sorted(p)))
                if d is not None:
                    cut.append(d if c else -d)
        cuts.add(tuple(sorted(set(cut))))
    for clause in sorted(cuts):
        if any(v in chosen for v in clause):
            raise ValueError('separated cut is already satisfied')
        solver.add_clause(list(clause))
    return cuts


def solve(row, budget, structural):
    mask, maximum, sample, _, *endpoint = row
    clauses, delete, picked, degree, blue = build(mask, maximum, sample, structural, endpoint or None)
    if clauses is None:
        return {'status': 'static'}
    iteration = 0
    added = 0
    with Solver(name='cadical195', bootstrap_with=clauses) as solver:
        solver.conf_budget(budget)
        while iteration < 10:
            result = solver.solve_limited()
            if result is not True:
                return {'status': 'unsat' if result is False else 'budget', 'rounds': iteration, 'cuts': added,
                        'conflicts': solver.accum_stats()['conflicts']}
            model = set(solver.get_model())
            if structural:
                cuts = add_cuts(solver, blue, delete, model)
                if cuts:
                    iteration += 1
                    added += len(cuts)
                    continue
            return {'status': 'survivor', 'rounds': iteration, 'cuts': added,
                    'deleted': [e for e, v in delete.items() if v in model],
                    'chosen': [t for t, v in picked.items() if v in model],
                    'red_seven': [i for i, v in enumerate(degree) if v in model]}
    return {'status': 'cut rounds', 'rounds': iteration, 'cuts': added}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--budget', type=int, default=3000)
    parser.add_argument('--structural', action='store_true')
    parser.add_argument('--endpoints', action='store_true')
    parser.add_argument('--max-classes', type=int)
    parser.add_argument('--start', type=int, default=0)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    receipt = Path(__file__).with_name('target33-nine-signs.json')
    rows = json.loads(receipt.read_text())['endpoint_refined' if args.endpoints else 'classes']
    if args.max_classes is None:
        selected = rows[args.start:]
    else:
        selected = rows[args.start:args.start + args.max_classes]
    counter = Counter()
    results = []
    for i, row in enumerate(selected, args.start):
        answer = solve(row, args.budget, args.structural)
        counter[answer['status']] += 1
        results.append([row[0], answer])
        if i % 20 == 0 or answer['status'] == 'survivor':
            print(i, row[0], answer['status'], dict(counter), flush=True)
    print(dict(counter), flush=True)
    if args.out:
        args.out.write_text(json.dumps({'counts': counter, 'results': results}, separators=(',', ':')) + '\n')


if __name__ == '__main__':
    main()
