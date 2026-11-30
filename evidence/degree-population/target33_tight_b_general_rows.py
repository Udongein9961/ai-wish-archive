"""Exterior row separation with all packings and degree labels left variable."""

import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from target33_tight_b_cert import POINTS, SEVEN_BITS, atlas, template
from target33_nine_signs import OPTIMUM
from target33_tight_b_rows import ALL, PAIRS, POP, blue_graph, mask, row_space


def matching_capacity(neighbors, vertices):
    if not vertices:
        return 0
    available = [v for v in POINTS if vertices >> v & 1]
    x = min(available, key=lambda v: (neighbors[v] & vertices).bit_count())
    vertices ^= 1 << x
    choices = neighbors[x] & vertices
    best = 0
    upper = (vertices.bit_count() + 1) // 2
    while choices and best < upper:
        y = choices & -choices
        choices ^= y
        best = max(best, 1 + matching_capacity(neighbors, vertices ^ y))
    return best if best == upper else max(best, matching_capacity(neighbors, vertices))


def paired_row_capacities(rows, blue, red):
    options = np.zeros((len(rows), len(POINTS)), dtype=np.uint16)
    for x, y in PAIRS:
        if x ^ 1 == y:
            continue
        points = mask((x, y))
        if blue[x] >> y & 1:
            supports = (rows & points == points) & (rows & (blue[x] & blue[y]) == 0)
        else:
            common = red[x] & red[y]
            supports = (rows & points == 0) & (rows & common == common)
        options[supports, x] |= 1 << y
        options[supports, y] |= 1 << x
    capacities = np.empty((len(rows), 2), dtype=np.int8)
    for i, (row, neighbors) in enumerate(zip(rows, options.tolist())):
        bits = int(row)
        capacities[i, 0] = matching_capacity(neighbors, ALL ^ bits)
        capacities[i, 1] = matching_capacity(neighbors, bits)
    return capacities


def matrix(sign, deleted, force_packing=False, matching=False, packing=None):
    blue = blue_graph(sign, deleted)
    red = [ALL ^ 1 << x ^ blue[x] for x in POINTS]
    losses = [8 - v.bit_count() for v in blue]
    triples = [t for t in combinations(POINTS, 3)
               if all(red[x] >> y & 1 for x, y in combinations(t, 2)) and not red[t[0]] & red[t[1]] & red[t[2]]]
    goal = 11 + deleted.bit_count()
    forced = []
    if packing is not None:
        if len(packing) != goal or any(t not in triples for t in packing):
            raise ValueError('invalid fixed packing')
        triples = list(packing)
        forced = list(range(goal))
    elif force_packing:
        edge_bits = {e: 1 << i for i, e in enumerate(PAIRS)}
        triangles = [sum(edge_bits[e] for e in combinations(t, 2)) for t in triples]
        if OPTIMUM(triangles) < goal:
            return None
        possible = [(t, flag) for t, flag in zip(triples, triangles)
                    if 1 + OPTIMUM([other for other in triangles if not flag & other]) >= goal]
        triples, triangles = map(list, zip(*possible))
        forced = [i for i in range(len(triples)) if OPTIMUM(triangles[:i] + triangles[i+1:]) < goal]
    original_rows = row_space(blue, red, [triples[i] for i in forced])
    completed, _ = template(sign)
    zero = [t for t in triples if all(not completed[x] >> y & 1 for x, y in combinations(t, 2))]

    def filter_rows(rows, candidates, necessary):
        packets = [mask(t) for t in candidates]
        capacities = np.zeros(len(rows), dtype=np.int16)
        for packet in packets:
            capacities += (rows & packet) != 0
        rows = rows[capacities >= necessary]
        union = {e: 0 for e in PAIRS}
        for t, packet in zip(candidates, packets):
            for e in combinations(t, 2):
                union[e] |= packet
        offers = np.zeros(len(rows), dtype=np.int16)
        for vertices in union.values():
            if vertices:
                offers += (rows & vertices) != 0
        return rows[offers >= 3 * necessary]

    original_rows = filter_rows(original_rows, triples, goal)
    original_rows = filter_rows(original_rows, zero, 11)
    a_types = (POP[original_rows] >= 4) & (POP[original_rows] <= 10)
    b_types = (POP[original_rows] >= 2) & (POP[original_rows] <= 9)
    if matching:
        capacities = paired_row_capacities(original_rows, blue, red)
        a_types &= (capacities[:, 0] + POP[original_rows] >= 10) & (POP[original_rows] - capacities[:, 1] <= 9)
        b_types &= (capacities[:, 0] + POP[original_rows] >= 9) & (POP[original_rows] - capacities[:, 1] <= 8)
        capacities = np.r_[capacities[a_types], capacities[b_types]]
    a_rows = original_rows[a_types]
    b_rows = original_rows[b_types]
    rows = np.r_[a_rows, b_rows]
    exterior_a = np.r_[np.ones(len(a_rows), dtype=np.int8), np.zeros(len(b_rows), dtype=np.int8)]
    if not len(rows) or not triples:
        return None
    sizes = len(rows), len(triples), len(POINTS)
    totals = 16, goal, 8
    coefficient_rows, rhs = [], []

    def cap(ext, blocks, types, limit):
        column = np.zeros(sum(sizes), dtype=np.int8)
        if ext is not None:
            column[:sizes[0]] = ext
        for i, v in blocks:
            column[sizes[0] + i] += v
        for i, v in types:
            column[sizes[0] + sizes[1] + i] += v
        if sum(int(column[start:stop].max()) * n for (start, stop), n in zip(ranges, totals)) > limit:
            coefficient_rows.append(column)
            rhs.append(limit)

    def exact(ext, blocks, types, target):
        cap(ext, blocks, types, target)
        cap(-ext if ext is not None else None, [(i, -c) for i, c in blocks], [(i, -c) for i, c in types], -target)

    starts = (0, sizes[0], sizes[0] + sizes[1], sum(sizes))
    ranges = tuple(zip(starts, starts[1:]))
    exact(exterior_a, (), (), 7)
    cap(exterior_a * (11 - POP[rows]), (), list(enumerate(losses)), 14)
    if matching:
        # The red and blue completing pairs at an exterior point form matchings.
        red_mates = 23 - 2 * deleted.bit_count()
        blue_mates = 56 - deleted.bit_count()
        cap(-capacities[:, 0], (), (), -red_mates)
        cap(-capacities[:, 1], (), (), -blue_mates)
        cap(np.maximum(9 + exterior_a - POP[rows], 0), (), (), red_mates)
        cap(np.maximum(POP[rows] - 8 - exterior_a, 0), (), (), blue_mates)
    for x in POINTS:
        seen_blue = (rows >> x & 1).astype(np.int8)
        exact(seen_blue, (), [(x, -2)], 7 + losses[x])
        red_outer_a = (1 - seen_blue) * exterior_a
        red_inner_a = [(y, -1) for y in POINTS if red[x] >> y & 1]
        cap(-red_outer_a, (), [(x, -2), *red_inner_a], -7)
        cap(None, (), [(x, 1)], 1)
        if not losses[x]:
            common = [v for v in POINTS if blue[x] >> v & 1 and v != x ^ 1]
            graph = sum(SEVEN_BITS[a, b] for a, b in combinations(range(7), 2) if blue[common[a]] >> common[b] & 1)
            if graph not in atlas('9,8'):
                cap(None, (), [(x, 1)], 0)
            if graph not in atlas('8,8'):
                cap(None, (), [(x, -1)], -1)
    cap(None, (), [(x, -1) for x in POINTS if not losses[x]], -3)

    at_x = [[] for _ in POINTS]
    by_color = [[[], []] for _ in POINTS]
    through = [[] for _ in POINTS]
    for i, t in enumerate(triples):
        for x in t:
            through[x].append((i, -2))
        cap((rows & mask(t)) == 0, [(i, 16)], (), 16)
        if i in forced:
            cap(None, [(i, -1)], (), -1)

    for x, y in PAIRS:
        pts = mask((x, y))
        is_blue = bool(blue[x] >> y & 1)
        red_common = red[x] & red[y]
        blue_common = blue[x] & blue[y]
        both_red = (rows & pts) == 0
        both_blue = (rows & pts) == pts
        if is_blue:
            cap(both_blue, (), (), 7 - blue_common.bit_count())
            cap(both_red, (), [(x, 2), (y, 2)], 9 - red_common.bit_count())
        else:
            for first, second in ((x, y), (y, x)):
                cap(both_red, (), [(first, 1)], 8 - red_common.bit_count())
                cap(both_blue, (), [(first, -1), (second, -2)], 8 - blue_common.bit_count())
        if x ^ 1 == y:
            continue
        valid = both_blue & ((rows & blue_common) == 0) if is_blue else both_red & ((rows & red_common) == red_common)
        selected = [(i, 1) for i, t in enumerate(triples) if x in t and y in t]
        cap(None, selected, (), 1)
        cap(-valid.astype(np.int8), [(i, -1) for i, _ in selected], (), -1)
        at_x[x].append(valid)
        at_x[y].append(valid)
        if matching:
            by_color[x][is_blue].append((y, valid))
            by_color[y][is_blue].append((x, valid))
    for x, eligible in enumerate(at_x):
        cap(-np.logical_or.reduce(eligible).astype(np.int8), through[x], (), -len(eligible))
        if matching:
            for colored in by_color[x]:
                for size in sorted({2, len(colored)}):
                    for group in combinations(colored, size):
                        if not group:
                            continue
                        neighbors, choices = zip(*group)
                        blocks = [(i, -sum(y in t for y in neighbors)) for i, t in enumerate(triples) if x in t]
                        cap(-np.logical_or.reduce(choices).astype(np.int8), blocks, (), -len(group))
    for c, graph in ((0, red), (1, blue)):
        for k, bound in ((3, 5), (4, 2), (5, 0)):
            for t in combinations(POINTS, k):
                if not all(graph[x] >> y & 1 for x, y in combinations(t, 2)):
                    continue
                common = ALL
                for v in t:
                    common &= graph[v]
                pts = mask(t)
                cap((rows & pts) == (pts if c else 0), (), (), bound - common.bit_count() - c)
    return np.array(coefficient_rows, dtype=np.int8), np.array(rhs, dtype=np.int32), ranges, totals


def integer_scores(weights, coefficients):
    scores = np.zeros(coefficients.shape[1], dtype=np.int64)
    for i in np.flatnonzero(weights):
        scores += weights[i] * coefficients[i]
    return scores


def replay(model, certificate):
    if model is None:
        if certificate != {'empty': True}:
            raise ValueError('wrong row-space emptiness receipt')
        return
    A, b, ranges, totals = model
    weights = np.zeros(len(b), dtype=np.int64)
    if len(b) > 100000 or any(abs(int(v)) >= 128 for v in b):
        raise ValueError('matrix exceeds exact arithmetic bounds')
    for i, weight in certificate['weights']:
        if not 0 <= i < len(weights) or not 0 < weight <= 10 ** 8 or weights[i]:
            raise ValueError('invalid multiplier')
        weights[i] = weight
    aggregate = integer_scores(weights, A)
    lower = sum(int(aggregate[a:b].min()) * n for (a, b), n in zip(ranges, totals))
    if lower <= int(weights @ b):
        raise ValueError('integer multipliers do not separate')


def solve(model):
    if model is None:
        return 'excluded', {'empty': True}
    A, b, ranges, totals = model
    exact = np.zeros((len(ranges), A.shape[1]), dtype=np.int8)
    for i, (a, z) in enumerate(ranges):
        exact[i, a:z] = 1
    chosen = set()
    for a, z in ranges:
        chosen.update(int(i) for i in np.linspace(a, z - 1, min(128, z - a), dtype=int))
    pick = np.ones(A.shape[1], dtype=bool)
    for _ in range(55):
        subset = sorted(chosen)
        dual = linprog(np.r_[b, -np.array(totals)], A_ub=np.c_[-A[:, subset].T, exact[:, subset].T],
                       b_ub=np.zeros(len(subset)), bounds=[(0, 1)] * len(b) + [(None, None)] * len(totals), method='highs')
        if not dual.success:
            return 'dual', [dual.status, len(subset)]
        if dual.fun >= -1e-8:
            return 'no separator', [int(v) for v in A.shape] + [len(subset)]
        weights = np.rint(dual.x[:len(b)] * 10 ** 8).astype(np.int64)
        scores = integer_scores(weights, A)
        low = sum(n * int(scores[a:z].min()) for (a, z), n in zip(ranges, totals))
        if low > int(weights @ b):
            certificate = {'weights': [[i, int(v)] for i, v in enumerate(weights) if v]}
            replay(model, certificate)
            return 'excluded', certificate
        pick[subset] = False
        for a, z in ranges:
            candidates = np.flatnonzero(pick[a:z]) + a
            if len(candidates) <= 96:
                chosen.update(int(i) for i in candidates)
            else:
                arrivals = np.argpartition(scores[candidates], 96)[:96]
                chosen.update(int(candidates[i]) for i in arrivals)
        if len(chosen) == len(subset):
            return 'rounding', len(subset)
    return 'round limit', len(chosen)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('sign', type=int)
    p.add_argument('deleted', type=int)
    p.add_argument('--out', type=Path)
    p.add_argument('--replay', action='store_true')
    p.add_argument('--force-packing', action='store_true')
    p.add_argument('--matching', action='store_true')
    a = p.parse_args()
    model = matrix(a.sign, a.deleted, a.force_packing, a.matching)
    if a.replay:
        replay(model, json.loads(a.out.read_text()))
        print(a.sign, a.deleted, 'replayed', flush=True)
        return
    status, data = solve(model)
    print(a.sign, a.deleted, status, data if status != 'excluded' else (0 if model is None else model[0].shape), flush=True)
    if a.out and status == 'excluded':
        a.out.write_text(json.dumps(data, separators=(',', ':')) + '\n')


if __name__ == '__main__':
    main()
