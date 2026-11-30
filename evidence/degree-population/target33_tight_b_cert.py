"""Replayable local projection for the saturated balanced root at order 33."""

import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import gzip
from itertools import combinations, permutations
import json
from pathlib import Path
from threading import Timer

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver

from target33_nine_cert import replay, side_rules, static_rules
from target33_nine_signs import BITS, FOURS, OPTIMUM, RED_RAYS, SAIL, TRIS_AT, eligible, items, tri_flags


HERE = Path(__file__).resolve().parent
POINTS = range(16)
SEVEN_EDGES = list(combinations(range(7), 2))
SEVEN_BITS = {p: 1 << i for i, p in enumerate(SEVEN_EDGES)}


@lru_cache(maxsize=2)
def atlas(degrees='9,8'):
    rows = json.loads((SAIL / 'common-edge-graphs.json').read_text())
    open_ids = json.loads((SAIL / 'common-eight-star-filter3.json').read_text())[degrees]['open']
    accepted = set()
    for p in permutations(range(7)):
        translation = [SEVEN_BITS[tuple(sorted((p[a], p[b])))] for a, b in SEVEN_EDGES]
        for i in open_ids:
            graph = rows[i][0]
            accepted.add(sum(flag for (a, b), flag in zip(SEVEN_EDGES, translation) if graph[a] >> b & 1))
    return accepted


def template(mask):
    blue = [1 << (v ^ 1) for v in POINTS]
    edges = []
    for i, j in combinations(range(8), 2):
        crossed = bool(mask & BITS.get((i, j), 0))
        for s in (0, 1):
            a, b = 2 * i + s, 2 * j + (s ^ crossed)
            edges.append((a, b))
            blue[a] |= 1 << b
            blue[b] |= 1 << a
    return blue, edges


def atlas_guard(flag, colors, accepted, pool, clauses):
    baseline = sum(flag for flag, _ in colors)
    allowed = []
    subset = baseline
    while True:
        if subset in accepted:
            allowed.append(subset)
        if not subset:
            break
        subset = (subset - 1) & baseline

    @lru_cache(maxsize=None)
    def stem(i, rows):
        if not rows:
            return False
        if len(rows) == 1 << (len(colors) - i):
            return True
        bit, delete = colors[i]
        with_blue = stem(i + 1, tuple(q ^ bit for q in rows if q & bit))
        with_red = stem(i + 1, tuple(q for q in rows if not q & bit))
        if with_blue == with_red:
            return with_blue
        node = pool.id()
        for sign, branch in ((delete, with_blue), (-delete, with_red)):
            if branch is False:
                clauses.append([-node, sign])
            elif branch is not True:
                clauses.append([-node, sign, branch])
        return node

    node = stem(0, tuple(sorted(allowed)))
    if node is False:
        clauses.append([-flag])
    elif node is not True:
        clauses.append([-flag, node])


def projection(mask, maximum, strong=False, return_metadata=False):
    blue, edges = template(mask)
    pool = IDPool()
    delete = {p: pool.id() for p in edges}
    formula = []

    def atmost(lits, bound, guard=()):
        if bound < 0:
            formula.append(list(guard))
        elif bound < len(lits):
            enc = EncType.cardnetwrk if len(lits) > 120 and 15 < bound < len(lits) - 15 else EncType.seqcounter
            formula.extend([*guard, *c] for c in CardEnc.atmost(lits, bound=bound, vpool=pool, encoding=enc).clauses)

    def atleast(lits, bound, guard=()):
        atmost([-v for v in lits], len(lits) - bound, guard)

    def exactly(lits, bound):
        atmost(lits, bound)
        atleast(lits, bound)

    needed = []
    free = []
    chosen = []
    triangle_variables = {}
    through = defaultdict(list)
    at_leaf = defaultdict(list)
    for t in combinations(POINTS, 3):
        if len({x // 2 for x in t}) < 3:
            continue
        pairs = tuple(combinations(t, 2))
        price = [delete[e] for e in pairs if e in delete]
        if len(price) > maximum - 10:
            continue
        guards = []
        for w in POINTS:
            if w in t or w ^ 1 in t:
                continue
            guards.append([-delete[e] for x in t if (e := tuple(sorted((w, x)))) in delete])
        if not all(guards):
            continue
        flag = pool.id()
        chosen.append(flag)
        triangle_variables[t] = flag
        formula.extend([[-flag, d] for d in price])
        formula.extend([[-flag, *g] for g in guards])
        for e in pairs:
            through[e].append(flag)
        for x in t:
            at_leaf[x].append(flag)
        if price:
            for _ in range(len(price) - 1):
                waste = pool.id()
                needed.append(waste)
                formula.append([-flag, waste])
        else:
            free.append(flag)

    for uses in through.values():
        atmost(uses, 1)
    for e, d in delete.items():
        unused = pool.id()
        formula.append([-d, *through[e], unused])
        needed.append(unused)
    values = list(delete.values())
    atleast(values, 3)
    atmost(values, 11 if strong else 12)
    atleast(free, 11)
    atmost(needed, maximum - 11)
    atmost([*needed, *(-v for v in free)], len(free) - 11)
    if strong:
        atmost([*chosen, *(-v for v in values)], len(values) + 11)

    mark = [pool.id() for _ in POINTS]
    saturated = []
    exactly(mark, 8)
    allow_atlas = atlas()
    if strong:
        balanced_atlas = atlas('8,8')
        charged = []
        for e, d in delete.items():
            for v in e:
                charged_end = pool.id()
                formula.append([-d, -mark[v], charged_end])
                charged.append(charged_end)
        atmost(charged, 7)
    clean = items(mask, eligible(tri_flags(mask) & ~TRIS_AT[8], FOURS))
    for x in POINTS:
        dels = [v for e, v in delete.items() if x in e]
        used = at_leaf[x]
        # A leaves need m red blocks internally and B leaves need m-1.
        atmost([*dels, mark[x], *(-v for v in used)], len(used) + 1)

        a_neighbors = []
        for y in POINTS:
            if y in (x, x ^ 1):
                continue
            e = tuple(sorted((x, y)))
            if e not in delete:
                a_neighbors.append(mark[y])
                continue
            flag = pool.id()
            formula.extend(([-flag, mark[y]], [-flag, delete[e]]))
            a_neighbors.append(flag)
        atmost([*dels, *(-v for v in a_neighbors)], len(a_neighbors) + 2)

        cap = OPTIMUM([t for t in clean if not t & RED_RAYS[x]])
        atmost([*dels, *(-v for v in used)], len(used) + cap - 11)
        atmost(dels, 2 * (cap - 8) + 1)

        sat = pool.id()
        saturated.append(sat)
        formula.append([-sat, mark[x]])
        formula.extend([[-sat, -v] for v in dels])
        if strong:
            formula.append([sat, -mark[x], *dels])
        common = [y for y in POINTS if blue[x] >> y & 1 and y != x ^ 1]
        colors = [(SEVEN_BITS[a, b], delete[common[a], common[b]]) for a, b in SEVEN_EDGES
                  if (common[a], common[b]) in delete]
        atlas_guard(sat, colors, allow_atlas, pool, formula)
        if strong:
            sat_balance = pool.id()
            formula.append([sat_balance, mark[x], *dels])
            atlas_guard(sat_balance, colors, balanced_atlas, pool, formula)
    atleast(saturated, 3)
    if return_metadata:
        return formula, blue, delete, mark, saturated, triangle_variables
    return formula, blue, delete


def typed_rules(blue, delete, mark, witness, groups):
    actual = blue[:]
    for i, (a, b) in enumerate(delete):
        if witness >> i & 1:
            actual[a] ^= 1 << b
            actual[b] ^= 1 << a
    full = (1 << len(blue)) - 1
    red = [full ^ 1 << x ^ actual[x] for x in POINTS]
    clauses = set()

    def forbid(x, y, graph_color, vertices, neighbor_color, label_guard):
        facts = [((x, y), graph_color)]
        facts.extend((tuple(sorted((z, w))), neighbor_color) for z in (x, y) for w in vertices)
        clause = set(label_guard)
        clause.update(delete[e] if c else -delete[e] for e, c in facts if e in delete)
        clauses.add(tuple(sorted(clause)))

    for x, y in combinations(POINTS, 2):
        own_blue = bool(actual[x] >> y & 1)
        labels = [(x, bool(groups >> x & 1)), (y, bool(groups >> y & 1))]
        r1, r2 = [7 if a else 8 for _, a in labels]
        b1, b2 = 16 - r1, 16 - r2
        label_guard = [-mark[v] if a else mark[v] for v, a in labels]
        blue_common = [v for v in POINTS if (actual[x] & actual[y]) >> v & 1]
        red_common = [v for v in POINTS if (red[x] & red[y]) >> v & 1]
        if own_blue:
            # The root contributes one additional common blue neighbor.
            if len(blue_common) > 7:
                forbid(x, y, True, blue_common[:8], True, ())
            cap_red = 33 - 2 * (b1 + b2) + 8
            if len(red_common) > cap_red:
                forbid(x, y, True, red_common[:cap_red + 1], False, label_guard)
        else:
            own_cap = min(r1, r2)
            if len(red_common) > own_cap:
                forbid(x, y, False, red_common[:own_cap + 1], False, label_guard)
            cap_blue = 32 - 2 * (r1 + r2) + own_cap
            if len(blue_common) > cap_blue:
                forbid(x, y, False, blue_common[:cap_blue + 1], True, label_guard)
    return sorted(clauses)


def exterior_clause(mask, entry, delete, mark, picked):
    from target33_tight_b_rows import matrix, replay as replay_rows

    witness, certificate = entry
    edges = witness['deletions']
    groups = witness['groups']
    if not 0 <= edges < 1 << len(delete) or not 0 <= groups < 1 << len(mark):
        raise ValueError('exterior witness mask out of range')
    packing = [tuple(t) for t in witness['blocks']]
    used = [pair for t in packing for pair in combinations(t, 2)]
    if len(set(used)) != len(used) or any(t not in picked for t in packing):
        raise ValueError('nonexclusive exterior witness packing')
    replay_rows(matrix(mask, witness), certificate)
    return tuple([(-v if edges >> i & 1 else v) for i, v in enumerate(delete.values())]
                 + [(-v if groups >> i & 1 else v) for i, v in enumerate(mark)]
                 + [-picked[t] for t in packing])


@lru_cache(maxsize=None)
def template_automorphisms(mask):
    def sign(x, y):
        return bool(mask & BITS.get(tuple(sorted((x, y))), 0))

    bits = [(x, y, sign(x, y)) for x, y in combinations(range(1, 8), 2)]
    images = []
    for p in permutations(range(8)):
        flip = [sign(p[0], p[i]) for i in range(8)]
        if any(sign(p[x], p[y]) != (old ^ flip[x] ^ flip[y]) for x, y, old in bits):
            continue
        for uniform in (0, 1):
            images.append(tuple(2 * p[x // 2] + (x % 2 ^ flip[x // 2] ^ uniform) for x in POINTS))
    return images


def exterior_orbit(mask, entry, delete, mark, picked):
    original = exterior_clause(mask, entry, delete, mark, picked)
    witness, _ = entry
    active = {tuple(t) for t in witness['blocks']}
    copies = set()
    for p in template_automorphisms(mask):
        images = {v: delete[tuple(sorted((p[x], p[y])))] for (x, y), v in delete.items()}
        images.update((v, mark[p[x]]) for x, v in enumerate(mark))
        images.update((picked[t], picked[tuple(sorted(p[x] for x in t))]) for t in active)
        copies.add(tuple(sorted(images[v] if v > 0 else -images[-v] for v in original)))
    return sorted(copies)


def geometry_orbit(mask, cap, entry, delete, known_model=None):
    removed, method, certificate = entry
    if not 0 <= removed < 1 << len(delete):
        raise ValueError('invalid geometry receipt')
    if type(method) is bool or method == 'rows-matching':
        from target33_tight_b_general_rows import matrix, replay as replay_rows
        model = matrix(mask, removed, bool(method), matching=method == 'rows-matching') if known_model is None else known_model
        replay_rows(model, certificate)
    elif method in ('cross', 'cross-complete'):
        from target33_tight_b_cross import build
        model = build(mask, cap, removed, complete=method == 'cross-complete') if known_model is None else known_model
        replay(model, certificate)
    elif method == 'packing-cover':
        from target33_tight_b_packing import check
        check(mask, cap, removed, certificate)
    else:
        raise ValueError('unknown geometry proof method')
    copies = set()
    for image in template_automorphisms(mask):
        clauses = []
        for i, (x, y) in enumerate(delete):
            v = delete[tuple(sorted((image[x], image[y])))]
            clauses.append(-v if removed >> i & 1 else v)
        copies.add(tuple(sorted(clauses)))
    return sorted(copies)


def case(mask, cap, proof, seconds, rounds, strong=False, pairs=False, journal=None, geometry=False, extended=False):
    formula, blue, delete, mark, sat_high, picked = projection(mask, cap, strong, return_metadata=True)
    static = static_rules(blue, delete)
    formula.extend(static)
    if () in static or [] in formula:
        if proof is not None and proof != {'static': True}:
            raise ValueError(f'wrong static proof at {mask}')
        return 'static', {'static': True}
    if proof is not None:
        cuts = set()
        for entry in proof['witnesses']:
            witness, groups = entry if pairs else (entry, 0)
            if not 0 <= witness < 1 << len(delete):
                raise ValueError(f'wrong witness range at {mask}')
            if pairs:
                if not 0 <= groups < 1 << len(mark):
                    raise ValueError(f'wrong degree mask range at {mask}')
                cuts.update(typed_rules(blue, delete, mark, witness, groups))
            cuts.update(side_rules(blue, delete, witness))
        if ('exterior' in proof or 'geometry' in proof) and journal is None:
            raise ValueError('row projection receipts need their corresponding option')
        for entry in proof.get('exterior', []):
            formula.extend(exterior_orbit(mask, entry, delete, mark, picked))
        for entry in proof.get('geometry', []):
            formula.extend(geometry_orbit(mask, cap, entry, delete))
        replay([*formula, *sorted(cuts)], proof['proof'])
        return 'RUP', proof

    witnesses, cuts = [], set()
    outside = [json.loads(line) for line in journal.read_text().splitlines()] if journal is not None and journal.is_file() else []
    for entry in outside:
        formula.extend(geometry_orbit(mask, cap, entry, delete) if geometry else exterior_orbit(mask, entry, delete, mark, picked))
    with Solver(name='glucose4', bootstrap_with=formula, with_proof=True) as sat:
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
                proof = {'witnesses': witnesses, 'proof': trace}
                if journal is not None:
                    proof['geometry' if geometry else 'exterior'] = outside
                case(mask, cap, proof, 0, 0, strong, pairs, journal, geometry)
                return 'RUP', proof
            if answer is None:
                return 'budget', sat.accum_stats()['conflicts']
            model = set(sat.get_model())
            witness = sum(1 << i for i, v in enumerate(delete.values()) if v in model)
            groups = sum(1 << i for i, v in enumerate(mark) if v in model)
            new = set(side_rules(blue, delete, witness))
            if pairs:
                new.update(typed_rules(blue, delete, mark, witness, groups))
            new = sorted(new - cuts)
            if not new:
                current = {'deletions': witness, 'groups': groups, 'blocks': [t for t, v in picked.items() if v in model]}
                if journal is None:
                    return 'local coloring', current
                if geometry:
                    from target33_tight_b_general_rows import matrix, solve
                    exterior_model = matrix(mask, witness, True)
                    status, receipt = solve(exterior_model)
                    method = True
                    if status != 'excluded' and extended:
                        del exterior_model
                        exterior_model = matrix(mask, witness, True, matching=True)
                        status, receipt = solve(exterior_model)
                        method = 'rows-matching'
                    if status != 'excluded' and extended:
                        from target33_tight_b_packing import search_cover
                        del exterior_model
                        exterior_model = None
                        print(mask, 'checking individual packings for deletion mask', witness, flush=True)
                        packing_cover = search_cover(mask, cap, witness, min(seconds, 30))
                        if packing_cover is not None:
                            status, receipt = 'excluded', packing_cover
                            method = 'packing-cover'
                    if status == 'excluded':
                        entry = [witness, method, receipt]
                    else:
                        from target33_tight_b_cross import build, refute
                        exterior_model = build(mask, cap, witness)
                        cross, trace = refute(exterior_model, seconds)
                        method = 'cross'
                        if cross != 'RUP' and extended:
                            exterior_model = build(mask, cap, witness, complete=True)
                            cross, trace = refute(exterior_model, seconds)
                            method = 'cross-complete'
                        if cross != 'RUP':
                            return 'geometry ' + status, {'witness': current, 'receipt': receipt, 'cross': [cross, trace]}
                        entry = [witness, method, trace]
                    orbit = geometry_orbit(mask, cap, entry, delete, exterior_model)
                else:
                    from target33_tight_b_rows import matrix, solve
                    status, receipt = solve(matrix(mask, current))
                    if status != 'excluded':
                        return 'exterior ' + status, {'witness': current, 'receipt': receipt}
                    entry = [current, receipt]
                    orbit = exterior_orbit(mask, entry, delete, mark, picked)
                if all(any(v in model for v in clause) for clause in orbit):
                    raise ValueError(f'exterior separator did not reject witness at {mask}')
                for clause in orbit:
                    sat.add_clause(clause)
                outside.append(entry)
                with journal.open('a') as out:
                    out.write(json.dumps(entry, separators=(',', ':')) + '\n')
                print(mask, 'geometry witnesses' if geometry else 'exterior witnesses', len(outside), 'clauses added', len(orbit), flush=True)
                continue
            for clause in new:
                if any(v in model for v in clause):
                    raise ValueError(f'separation did not reject coloring at {mask}')
                sat.add_clause(clause)
            cuts.update(new)
            witnesses.append([witness, groups] if pairs else witness)
    return 'round limit', len(witnesses)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ids', nargs='+', type=int)
    p.add_argument('--seconds', type=int, default=12)
    p.add_argument('--rounds', type=int, default=20)
    p.add_argument('--out', type=Path)
    p.add_argument('--replay', action='store_true')
    p.add_argument('--skip-existing', action='store_true')
    p.add_argument('--strong', action='store_true')
    p.add_argument('--pairs', action='store_true')
    p.add_argument('--exterior', action='store_true')
    p.add_argument('--geometry', action='store_true')
    p.add_argument('--extended', action='store_true')
    a = p.parse_args()
    if (a.exterior or a.geometry) and not (a.strong and a.pairs):
        p.error('--exterior and --geometry require --strong and --pairs')
    if a.exterior and a.geometry:
        p.error('choose one row projection mode')
    if a.extended and not a.geometry:
        p.error('--extended requires --geometry')
    if a.out is None:
        a.out = HERE / ('target33-tight-b-extended-proofs' if a.extended else 'target33-tight-b-proofs')
    rows = {int(x): q for x, q in json.loads((SAIL / 'neighborhood-zero-blocks.json').read_text())['8'].items() if q >= 11}
    ids = list(rows) if a.ids is None else a.ids
    print('signs', len(rows), 'atlas labeled graphs', len(atlas()), flush=True)
    a.out.mkdir(exist_ok=True)
    totals = Counter()
    for mask in ids:
        variant = ('-strong' if a.strong else '') + ('-pairs' if a.pairs else '') + ('-exterior' if a.exterior else '') + ('-geometry' if a.geometry else '')
        dest = a.out / f'{mask}{variant}.json.gz'
        if dest.exists() and a.skip_existing:
            continue
        proof = json.loads(gzip.decompress(dest.read_bytes())) if a.replay else None
        journal = a.out / f'{mask}{variant}.jsonl' if a.exterior or a.geometry else None
        status, payload = case(mask, rows[mask], proof, a.seconds, a.rounds, a.strong, a.pairs, journal, a.geometry, a.extended)
        if status in ('static', 'RUP') and not a.replay:
            dest.write_bytes(gzip.compress(json.dumps(payload, separators=(',', ':')).encode(), mtime=0))
        if status == 'local coloring' or status.startswith(('exterior ', 'geometry ')):
            (a.out / f'{mask}{variant}-local.json').write_text(json.dumps(payload, separators=(',', ':')) + '\n')
        print(mask, status, len(payload['proof']) if status == 'RUP' else payload if status != 'static' else 0, flush=True)
        totals[status] += 1
    print(dict(totals), flush=True)


if __name__ == '__main__':
    main()
