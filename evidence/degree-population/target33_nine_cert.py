"""Build and replay projected nine-pair certificates for the extra profile."""

import argparse
from collections import Counter
import gzip
from itertools import combinations
import json
from pathlib import Path
from threading import Timer

from pysat.solvers import Solver

from target33_nine_local import build


HERE = Path(__file__).resolve().parent


def cycles(adj, vertices, lo=3, hi=5):
    """Yield the edge sets of unoriented cycles up to length five."""
    def extend(path):
        if len(path) >= lo and path[1] < path[-1] and adj[path[0]] >> path[-1] & 1:
            yield [tuple(sorted((a, b))) for a, b in zip(path, path[1:] + path[:1])]
        if len(path) < hi:
            for v in vertices:
                if v > path[0] and v not in path and adj[path[-1]] >> v & 1:
                    yield from extend((*path, v))

    for v in vertices:
        yield from extend((v,))


def static_rules(blue, delete):
    """Monotone cuts of the completed pattern and short red density cuts."""
    leaves = range(len(blue))
    full = (1 << len(blue)) - 1
    red = [full ^ (1 << v) ^ blue[v] for v in leaves]
    clauses = set()

    def blue_break(edges):
        return tuple(sorted({delete[e] for x, y in edges if (e := tuple(sorted((x, y)))) in delete}))

    for x, y in combinations(leaves, 2):
        if not blue[x] >> y & 1:
            continue
        common = blue[x] & blue[y]
        link = [v for v in leaves if common >> v & 1]

        def antecedent(vertices):
            return [(x, y), *((a, v) for a in (x, y) for v in vertices)]

        for six in combinations(link, 6):
            clauses.add(blue_break(antecedent(six)))
        for v in link:
            for neighbors in combinations([w for w in link if blue[v] >> w & 1], 3):
                clauses.add(blue_break([*antecedent((v, *neighbors)), *((v, w) for w in neighbors)]))
        for cycle in cycles(blue, link):
            vertices = sorted({v for e in cycle for v in e})
            clauses.add(blue_break([*antecedent(vertices), *cycle]))
        for four in combinations(link, 4):
            internal = list(combinations(four, 2))
            if any(a ^ 1 == b for a, b in internal):
                continue
            want = [-delete[e] for e in internal if e in delete]
            clauses.add(tuple(sorted((*blue_break(antecedent(four)), *want))))

    for x, y, z in combinations(leaves, 3):
        if not red[x] >> y & red[x] >> z & red[y] >> z & 1:
            continue
        common = red[x] & red[y] & red[z]
        link = [v for v in leaves if common >> v & 1]
        if len(link) > 5 or any((red[v] & common).bit_count() > 2 for v in link) or any(cycles(red, link)):
            return [()]
        for four in combinations(link, 4):
            internal = list(combinations(four, 2))
            if all(blue[a] >> b & 1 for a, b in internal):
                clauses.add(blue_break(internal))

    for six in combinations(leaves, 6):
        internal = list(combinations(six, 2))
        if not any(a ^ 1 == b for a, b in internal):
            clauses.add(tuple(-v for v in blue_break(internal)))
        potential = [(a, b) for a, b in internal if blue[a] >> b & 1]
        for thirteen in combinations(potential, 13):
            clauses.add(blue_break(thirteen))

    for seven in combinations(leaves, 7):
        marked = sum((x ^ 1) in seven for x in seven) // 2
        if marked >= 3:
            continue
        subset = sum(1 << i for i in seven)
        potential = sum((blue[x] & subset).bit_count() for x in seven) // 2
        if potential < 3:
            return [()]
        if potential > 5:
            continue
        available = blue_break(combinations(seven, 2))
        for flags in combinations(available, potential - 2):
            clauses.add(tuple(-v for v in flags))

    return sorted(clauses)


def side_rules(blue, delete, mask):
    """Witnessed cuts that fail on the supplied explicit coloring."""
    actual = blue[:]
    for i, (a, b) in enumerate(delete):
        if mask >> i & 1:
            actual[a] ^= 1 << b
            actual[b] ^= 1 << a
    leaves = range(len(blue))
    full = (1 << len(blue)) - 1
    red = [full ^ (1 << v) ^ actual[v] for v in leaves]
    clauses = set()

    def red_facts(yes, no=()):
        clause = {-delete[e] for x, y in yes if (e := tuple(sorted((x, y)))) in delete}
        clause.update(delete[e] for x, y in no if (e := tuple(sorted((x, y)))) in delete)
        clauses.add(tuple(sorted(clause)))

    for x, y, z in combinations(leaves, 3):
        if not red[x] >> y & red[x] >> z & red[y] >> z & 1:
            continue
        t = (x, y, z)
        base = list(combinations(t, 2))
        mask = red[x] & red[y] & red[z]
        link = [v for v in leaves if mask >> v & 1]

        def antecedent(vertices):
            return [*base, *((a, v) for a in t for v in vertices)]

        if len(link) > 5:
            red_facts(antecedent(link[:6]))
        for v in link:
            other = [w for w in link if red[v] >> w & 1]
            if len(other) >= 3:
                red_facts([*antecedent((v, *other[:3])), *((v, w) for w in other[:3])])
        for cycle in cycles(red, link):
            red_facts([*antecedent(sorted({v for e in cycle for v in e})), *cycle])
        for four in combinations(link, 4):
            internal = list(combinations(four, 2))
            if not any(red[a] >> b & 1 for a, b in internal):
                red_facts(antecedent(four), internal)
    for seven in combinations(leaves, 7):
        points = sum(1 << v for v in seven)
        if sum((red[v] & points).bit_count() for v in seven) < 38:
            continue
        red_facts([(a, b) for a, b in combinations(seven, 2) if red[a] >> b & 1][:19])
    return sorted(clauses)


def replay(formula, trace):
    if not trace or trace[-1] != '0':
        raise ValueError('the refutation must end by adding the empty clause')
    with Solver(name='minisat22', bootstrap_with=formula) as checker:
        for i, row in enumerate(trace):
            clause = [int(v) for v in row.split()]
            if not clause or clause[-1] != 0:
                raise ValueError(f'invalid proof row {i}')
            clause.pop()
            if checker.propagate(assumptions=[-v for v in clause])[0]:
                raise ValueError(f'clause {i} fails reverse unit propagation')
            checker.add_clause(clause)


def case(row, proof, budget, seconds, rounds):
    mask, maximum, sample, _, *endpoints = row
    formula, delete, picked, degrees, blue = build(mask, maximum, sample, False, endpoints or None)
    static = static_rules(blue, delete)
    formula.extend(static)
    if () in static:
        if proof is not None and proof != {'static': True}:
            raise ValueError(f'inconsistent static receipt on sign {mask}')
        return 'static', {'static': True}
    if proof is not None:
        cuts = set()
        for witness in proof['witnesses']:
            if not 0 <= witness < 1 << len(delete):
                raise ValueError(f'wrong witness range on sign {mask}')
            cuts.update(side_rules(blue, delete, witness))
        formula.extend(sorted(cuts))
        replay(formula, proof['proof'])
        return 'RUP', proof

    witnesses, cuts = [], set()
    with Solver(name='glucose4', bootstrap_with=formula, with_proof=True) as sat:
        sat.conf_budget(budget)
        for _ in range(rounds):
            timer = Timer(seconds, sat.interrupt)
            timer.start()
            try:
                answer = sat.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel()
                timer.join()
                sat.clear_interrupt()
            if answer is False:
                trace = [line for line in (sat.get_proof() or []) if not line.startswith('d ')]
                if not trace or trace[-1] != '0':
                    trace.append('0')
                case(row, {'witnesses': witnesses, 'proof': trace}, 0, 0, 0)
                return 'RUP', {'witnesses': witnesses, 'proof': trace}
            if answer is None:
                return 'budget', sat.accum_stats()['conflicts']
            model = set(sat.get_model())
            witness = sum(1 << i for i, v in enumerate(delete.values()) if v in model)
            new = sorted(set(side_rules(blue, delete, witness)) - cuts)
            if not new:
                return 'local coloring', witness
            for clause in new:
                if any(v in model for v in clause):
                    raise ValueError(f'cut already satisfied in sign {mask}')
                sat.add_clause(clause)
            witnesses.append(witness)
            cuts.update(new)
    return 'round limit', len(witnesses)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ids', nargs='+', type=int)
    p.add_argument('--budget', type=int, default=2500)
    p.add_argument('--seconds', type=int, default=8)
    p.add_argument('--rounds', type=int, default=30)
    p.add_argument('--out', type=Path, default=HERE / 'target33-nine-proofs')
    p.add_argument('--replay', action='store_true')
    p.add_argument('--skip-existing', action='store_true')
    p.add_argument('--static-only', action='store_true')
    a = p.parse_args()
    rows = json.loads((HERE / 'target33-nine-signs.json').read_text())['endpoint_refined']
    if a.ids is not None:
        selected = {row[0]: row for row in rows}
        rows = [selected[i] for i in a.ids]
    a.out.mkdir(exist_ok=True)
    counts = Counter()
    for row in rows:
        mask = row[0]
        dest = a.out / f'{mask}.json.gz'
        if dest.exists() and a.skip_existing:
            continue
        proof = json.loads(gzip.decompress(dest.read_bytes())) if a.replay else None
        status, payload = case(row, proof, a.budget, a.seconds, 0 if a.static_only else a.rounds)
        counts[status] += 1
        if status in ('RUP', 'static') and not a.replay:
            dest.write_bytes(gzip.compress(json.dumps(payload, separators=(',', ':')).encode(), mtime=0))
        print(mask, status, len(payload['proof']) if status == 'RUP' else payload if status != 'static' else 0, flush=True)
    print(dict(counts), flush=True)


if __name__ == '__main__':
    main()
