"""Independently replayable tight-B projection with all crossing pairs and mates."""

import argparse
from collections import Counter, defaultdict
import gzip
from itertools import combinations
import json
from pathlib import Path
from threading import Timer

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver

from target33_nine_cert import replay, static_rules
from target33_nine_signs import SAIL
from target33_tight_b_cert import POINTS, projection


HERE = Path(__file__).resolve().parent


def build(mask, maximum, removed=None, complete=False, packing=None):
    formula, blue, delete, mark, saturated, picked = projection(mask, maximum, True, return_metadata=True)
    formula.extend(static_rules(blue, delete))
    pool = IDPool(start_from=1 + max(abs(v) for c in formula for v in c))
    crossing = [[pool.id() for _ in POINTS] for _ in POINTS]
    fixed = {}
    if complete and removed is None:
        raise ValueError('complete projection requires a fixed deletion mask')
    if removed is not None:
        if not 0 <= removed < 1 << len(delete):
            raise ValueError('fixed deletion mask is out of range')
        fixed = {e: bool(removed >> i & 1) for i, e in enumerate(delete)}
        formula.extend([[v if fixed[e] else -v] for e, v in delete.items()])
    if packing is not None:
        if removed is None:
            raise ValueError('fixed packing requires a fixed deletion mask')
        if any(t not in picked for t in packing):
            return [[]]
        formula.extend([picked[t]] for t in packing)

    def neg(v):
        return not v if type(v) == bool else -v

    def add(lits):
        pending = []
        seen = set()
        for v in lits:
            if v is True:
                return
            if v is False:
                continue
            if -v in seen:
                return
            if v not in seen:
                seen.add(v)
                pending.append(v)
        formula.append(pending)

    def atmost(lits, bound, guard=()):
        bound -= sum(v is True for v in lits)
        pending = [v for v in lits if type(v) != bool]
        if bound < 0:
            formula.append(list(guard))
        elif bound < len(pending):
            encoding = EncType.cardnetwrk if len(pending) > 144 else EncType.seqcounter
            formula.extend([*guard, *c] for c in CardEnc.atmost(pending, bound, vpool=pool, encoding=encoding).clauses)

    def atleast(lits, bound, guard=()):
        atmost([neg(v) for v in lits], len(lits) - bound, guard)

    def color(x, y, is_blue):
        edge = tuple(sorted((x, y)))
        if edge in fixed:
            return is_blue != fixed[edge]
        if edge in delete:
            return -delete[edge] if is_blue else delete[edge]
        return (bool(blue[x] >> y & 1) == is_blue)

    def cross(x, u, is_blue):
        return crossing[x][u] if is_blue else -crossing[x][u]

    def conjunction(a, b):
        if type(a) == bool:
            return b if a else False
        if type(b) == bool:
            return a if b else False
        v = pool.id()
        formula.extend(([-v, a], [-v, b], [v, -a, -b]))
        return v

    def lex(row, next_row):
        same = True
        for x, y in zip(row, next_row):
            add([neg(same), -x, y])
            extend = pool.id()
            add([neg(same), x, y, extend])
            add([neg(same), -x, -y, extend])
            same = extend

    for u in POINTS:
        row = [crossing[x][u] for x in POINTS]
        # There are seven exterior A points and nine exterior B points.
        atleast(row, 4 if u < 7 else 2)
        atmost(row, 10 if u < 7 else 9)
        if u not in (6, 15):
            lex(row, [crossing[x][u + 1] for x in POINTS])

    all_a_incidence = []
    near = []
    for x in POINTS:
        removed_at_x = [v for e, v in delete.items() if x in e]
        balance = [*crossing[x], *(-v for v in removed_at_x)]
        for own_a, guard in ((True, (-mark[x],)), (False, (mark[x],))):
            expected = (9 if own_a else 7) + len(removed_at_x)
            atleast(balance, expected, guard)
            atmost(balance, expected, guard)
        sees_a = [cross(x, u, False) for u in range(7)]
        sees_a.extend(conjunction(color(x, y, False), mark[y]) for y in POINTS if x != y)
        atleast(sees_a, 5, (-mark[x],))
        atleast(sees_a, 7, (mark[x],))
        all_a_incidence.extend(sees_a)
        candidate = pool.id()
        near.append(candidate)
        formula.append([-candidate, saturated[x]])
        atmost(sees_a, 6, (-candidate,))
    atmost(all_a_incidence, 105)
    formula.append(near)

    use = defaultdict(list)
    for t, flag in picked.items():
        for e in combinations(t, 2):
            use[e].append(flag)
        for u in POINTS:
            formula.append([-flag, *(crossing[x][u] for x in t)])

    at_outside = defaultdict(list)
    by_outside_color = defaultdict(list)
    blocks_XXY = []
    for x, y in combinations(POINTS, 2):
        if x ^ 1 == y:
            continue
        choices = use[x, y][:]
        for is_blue in (False, True):
            base = color(x, y, is_blue)
            if base is False:
                continue
            observers = [(w, cx, cy) for w in POINTS if w not in (x, y)
                         and (cx := color(x, w, is_blue)) is not False
                         and (cy := color(y, w, is_blue)) is not False]
            for u in POINTS:
                mate = pool.id()
                if complete:
                    blocks_XXY.append((mate, x, y, u, is_blue))
                choices.append(mate)
                at_outside[x, u].append(mate)
                at_outside[y, u].append(mate)
                by_outside_color[u, is_blue].append(mate)
                add([-mate, base])
                add([-mate, cross(x, u, is_blue)])
                add([-mate, cross(y, u, is_blue)])
                for w, cx, cy in observers:
                    add([-mate, neg(cx), neg(cy), -cross(w, u, is_blue)])
        formula.append(choices)
        atmost(choices, 1)
    for choices in at_outside.values():
        atmost(choices, 1)
    if removed is not None:
        for u in POINTS:
            row = [crossing[x][u] for x in POINTS]
            c_red = by_outside_color[u, False]
            c_blue = by_outside_color[u, True]
            a = u < 7
            atleast([*row, *c_red], 10 if a else 9)
            atmost([*row, *(-v for v in c_blue)], len(c_blue) + (9 if a else 8))
        for x, y in combinations(POINTS, 2):
            known_blue = sum(color(x, v, True) and color(y, v, True) for v in POINTS if v not in (x, y))
            known_red = sum(color(x, v, False) and color(y, v, False) for v in POINTS if v not in (x, y))
            external_blue = [conjunction(cross(x, u, True), cross(y, u, True)) for u in POINTS]
            external_red = [conjunction(cross(x, u, False), cross(y, u, False)) for u in POINTS]
            if color(x, y, True):
                atmost(external_blue, 7 - known_blue)
            for a in (False, True):
                for b in (False, True):
                    guard = (-mark[x] if a else mark[x], -mark[y] if b else mark[y])
                    if color(x, y, True):
                        atmost(external_red, 9 - 2 * (a + b) - known_red, guard)
                    else:
                        r = 8 - (a or b)
                        atmost(external_red, r - known_red, guard)
                        atmost(external_blue, 2 * (a + b) + r - known_blue, guard)
    if complete:
        yy_edges = {e: pool.id() for e in combinations(POINTS, 2)}

        def yy(u, v, is_blue):
            red = yy_edges[tuple(sorted((u, v)))]
            return -red if is_blue else red

        for u in POINTS:
            red_degree = [yy(u, v, False) for v in POINTS if u != v]
            offset = 3 if u < 7 else 1
            # r_Y - b_X is -3 or -1, from the full red degree and the root edge.
            balance = [*red_degree, *(-crossing[x][u] for x in POINTS)]
            atmost(balance, 16 - offset)
            atleast(balance, 16 - offset)
            sees_a = [conjunction(cross(x, u, False), mark[x]) for x in POINTS]
            sees_a.extend(yy(u, v, False) for v in range(7) if u != v)
            atleast(sees_a, 5 if u < 7 else 7)
            all_a_incidence.extend(sees_a)
        atmost(all_a_incidence, 203)
        atleast(all_a_incidence, 203)

        yy_use = defaultdict(list)
        center_use = defaultdict(list)
        for u, v in yy_edges:
            center = pool.id()
            yy_use[u, v].append(center)
            center_use[u].append(center)
            center_use[v].append(center)
            formula.append([-center, yy(u, v, False)])
            for w in POINTS:
                if w not in (u, v):
                    formula.append([-center, -yy(u, w, False), -yy(v, w, False)])
            for is_blue in (False, True):
                for x in POINTS:
                    mate = pool.id()
                    yy_use[u, v].append(mate)
                    at_outside[x, u].append(mate)
                    at_outside[x, v].append(mate)
                    formula.extend(([-mate, yy(u, v, is_blue)],
                                    [-mate, cross(x, u, is_blue)],
                                    [-mate, cross(x, v, is_blue)]))
                    for w in POINTS:
                        if w not in (u, v):
                            formula.append([-mate, -yy(u, w, is_blue), -yy(v, w, is_blue),
                                            -cross(x, w, is_blue)])
                        if w != x:
                            add([-mate, neg(color(x, w, is_blue)), -cross(w, u, is_blue),
                                 -cross(w, v, is_blue)])
        for choices in center_use.values():
            formula.append(choices)
            atmost(choices, 1)
        for mate, x, y, u, is_blue in blocks_XXY:
            for v in POINTS:
                if v != u:
                    formula.append([-mate, -yy(u, v, is_blue), -cross(x, v, is_blue), -cross(y, v, is_blue)])

        blue_yyy = []
        for triple in combinations(POINTS, 3):
            block = pool.id()
            blue_yyy.append(block)
            for u, v in combinations(triple, 2):
                yy_use[u, v].append(block)
                formula.append([-block, yy(u, v, True)])
            for w in POINTS:
                if w not in triple:
                    formula.append([-block, *(-yy(v, w, True) for v in triple)])
                formula.append([-block, *(-cross(w, v, True) for v in triple)])
        count_yyy = 21 - removed.bit_count()
        atmost(blue_yyy, count_yyy)
        atleast(blue_yyy, count_yyy)
        for choices in (*yy_use.values(), *at_outside.values()):
            formula.append(choices)
            atmost(choices, 1)
    return formula


def refute(formula, seconds):
    with Solver(name='glucose4', bootstrap_with=formula, with_proof=True) as solver:
        timer = Timer(seconds, solver.interrupt)
        timer.start()
        try:
            answer = solver.solve_limited(expect_interrupt=True)
        finally:
            timer.cancel()
            timer.join()
            solver.clear_interrupt()
        if answer is not False:
            return ('SAT' if answer else 'budget'), solver.accum_stats()['conflicts']
        proof = [line for line in (solver.get_proof() or []) if not line.startswith('d ')]
    if not proof or proof[-1] != '0':
        proof.append('0')
    replay(formula, proof)
    return 'RUP', proof


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('ids', nargs='+', type=int)
    p.add_argument('--seconds', type=int, default=35)
    p.add_argument('--out', type=Path, default=HERE / 'target33-tight-b-cross-proofs')
    p.add_argument('--replay', action='store_true')
    p.add_argument('--deleted', type=int)
    p.add_argument('--complete', action='store_true')
    a = p.parse_args()
    caps = {int(x): q for x, q in json.loads((SAIL / 'neighborhood-zero-blocks.json').read_text())['8'].items() if q >= 11}
    a.out.mkdir(exist_ok=True)
    counts = Counter()
    for mask in a.ids:
        suffix = f'-{a.deleted}' if a.deleted is not None else ''
        variant = '-complete' if a.complete else ''
        dest = a.out / f'{mask}{suffix}{variant}.json.gz'
        formula = build(mask, caps[mask], a.deleted, a.complete)
        if a.replay:
            proof = json.loads(gzip.decompress(dest.read_bytes()))
            replay(formula, proof)
        else:
            status, proof = refute(formula, a.seconds)
            if status != 'RUP':
                counts[status] += 1
                print(mask, len(formula), status, proof, flush=True)
                continue
            dest.write_bytes(gzip.compress(json.dumps(proof, separators=(',', ':')).encode(), mtime=0))
        counts['RUP'] += 1
        print(mask, len(formula), 'RUP', len(proof), flush=True)
    print(dict(counts), flush=True)


if __name__ == '__main__':
    main()
