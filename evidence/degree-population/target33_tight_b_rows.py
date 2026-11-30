"""Integer-replayable exterior row constraints for a fixed tight-B witness."""

import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from target33_tight_b_cert import POINTS, template


ALL = (1 << len(POINTS)) - 1
PAIRS = tuple(combinations(POINTS, 2))
POP = np.array([i.bit_count() for i in range(ALL + 1)], dtype=np.int8)


def mask(points):
    return sum(1 << x for x in points)


def blue_graph(sign, removed):
    blue, potential = template(sign)
    if not 0 <= removed < 1 << len(potential):
        raise ValueError('deletion code is out of range')
    for i, (x, y) in enumerate(potential):
        if removed >> i & 1:
            blue[x] ^= 1 << y
            blue[y] ^= 1 << x
    return blue


def components(vertices, graph):
    rest = vertices
    while rest:
        first = rest & -rest
        component, frontier = 0, first
        while frontier:
            node = (frontier & -frontier).bit_length() - 1
            v = 1 << node
            frontier ^= v
            component |= v
            frontier |= graph[node] & vertices & ~component
        rest ^= component
        yield component


def row_space(blue, red, packing):
    rows = np.arange(ALL + 1, dtype=np.int32)
    rows = rows[(POP[rows] >= 2) & (POP[rows] <= 10)]
    for T in packing:
        rows = rows[(rows & mask(T)) != 0]
    for five in combinations(POINTS, 5):
        if all(red[x] >> y & 1 for x, y in combinations(five, 2)):
            rows = rows[(rows & mask(five)) != 0]
    for six in combinations(POINTS, 6):
        count = sum(red[x] >> y & 1 for x, y in combinations(six, 2))
        if count > 12:
            rows = rows[POP[rows & mask(six)] >= count - 12]
    for c, graph in ((0, red), (1, blue)):
        for t in combinations(POINTS, 3):
            if not all(graph[x] >> y & 1 for x, y in combinations(t, 2)):
                continue
            vertices = graph[t[0]] & graph[t[1]] & graph[t[2]]
            m = mask(t)
            neighborhood = rows if c else ALL ^ rows
            full = (neighborhood & m) == m
            # The blue root is in every blue link; an exterior vertex is red to it.
            if vertices.bit_count() + c >= 5:
                rows = rows[~full]
                continue
            keep = ~full | (POP[neighborhood & vertices] <= 2)
            parts = [vertices] if c and vertices else list(components(vertices, graph))
            for comp in parts:
                keep &= ~full | (POP[neighborhood & comp] <= 1)
            for v in POINTS:
                if vertices >> v & 1 and (graph[v] & vertices).bit_count() + c >= 2:
                    keep &= ~full | ((neighborhood >> v & 1) == 0)
            for independent in combinations([v for v in POINTS if vertices >> v & 1], 3):
                if not any(graph[x] >> y & 1 for x, y in combinations(independent, 2)):
                    keep &= ~full | ((neighborhood & mask(independent)) != 0)
            rows = rows[keep]
    return rows


def matrix(sign, witness):
    groups = witness['groups']
    packing = [tuple(t) for t in witness['blocks']]
    blue = blue_graph(sign, witness['deletions'])
    red = [ALL ^ (1 << x) ^ blue[x] for x in POINTS]
    lows = [bool(groups >> x & 1) for x in POINTS]
    if sum(lows) != 8 or len(packing) != 11 + witness['deletions'].bit_count():
        raise ValueError('inconsistent witness population or packing size')
    red_degree = [7 if l else 8 for l in lows]
    ext = row_space(blue, red, packing)
    consists = [(ext[(POP[ext] >= 4) & (POP[ext] <= 10)], True), (ext[(POP[ext] >= 2) & (POP[ext] <= 9)], False)]
    rows = np.r_[consists[0][0], consists[1][0]]
    outside_A = np.r_[np.ones(len(consists[0][0]), dtype=np.int8), np.zeros(len(consists[1][0]), dtype=np.int8)]
    if not len(rows):
        return None

    coeff = []
    rhs = []

    def cap(values, bound):
        values = np.asarray(values, dtype=np.int8)
        if int(max(values)) * 16 > bound:
            coeff.append(values)
            rhs.append(bound)

    def exact(values, target):
        cap(values, target)
        cap(-values, -target)

    exact(outside_A, 7)
    local_loss_a = sum(8 - blue[x].bit_count() for x in POINTS if lows[x])
    cap(outside_A * (11 - POP[rows]), 14 - local_loss_a)

    eligible_at = [[] for _ in POINTS]
    known_red_pairs = {p for t in packing for p in combinations(t, 2)}
    for x in POINTS:
        expected = 2 * (16 - red_degree[x]) - 1 - blue[x].bit_count()
        exact(((rows >> x) & 1).astype(np.int8), expected)
    for x, y in PAIRS:
        pts = mask((x, y))
        is_blue = bool(blue[x] >> y & 1)
        red_common = red[x] & red[y]
        blue_common = blue[x] & blue[y]
        both_red = (rows & pts) == 0
        both_blue = (rows & pts) == pts
        if is_blue:
            blue_cap = 7
            red_cap = 33 - 2 * (32 - red_degree[x] - red_degree[y]) + 8
        else:
            red_cap = min(red_degree[x], red_degree[y])
            blue_cap = 32 - 2 * (red_degree[x] + red_degree[y]) + red_cap
        cap(both_blue, blue_cap - blue_common.bit_count())
        cap(both_red, red_cap - red_common.bit_count())
        if is_blue and x ^ 1 == y or not is_blue and (x, y) in known_red_pairs:
            continue
        may_complete = both_blue & ((rows & blue_common) == 0) if is_blue else both_red & ((rows & red_common) == red_common)
        cap(-may_complete.astype(np.int8), -1)
        eligible_at[x].append(may_complete)
        eligible_at[y].append(may_complete)
    for eligible in eligible_at:
        if eligible:
            cap(-np.logical_or.reduce(eligible).astype(np.int8), -len(eligible))
    for c, graph in ((0, red), (1, blue)):
        for k, bound in ((3, 5), (4, 2), (5, 0)):
            for t in combinations(POINTS, k):
                if not all(graph[x] >> y & 1 for x, y in combinations(t, 2)):
                    continue
                common = ALL
                for v in t:
                    common &= graph[v]
                pts = mask(t)
                cap((rows & pts) == (pts if c else 0), bound - common.bit_count() - c)
    return np.array(coeff, dtype=np.int8), np.array(rhs, dtype=np.int32), len(rows)


def replay(matrix, receipt):
    if matrix is None:
        if receipt != {'empty': True}:
            raise ValueError('invalid empty row-space receipt')
        return
    A, b, size = matrix
    weights = np.zeros(len(b), dtype=np.int64)
    if size > 2 ** 17 or len(weights) > 10 ** 5 or any(abs(int(v)) >= 128 for v in b):
        raise ValueError('matrix exceeds exact integer replay bounds')
    for i, value in receipt['weights']:
        if not 0 <= i < len(weights) or not 0 < value <= 10 ** 8 or weights[i]:
            raise ValueError('invalid integer weight')
        weights[i] = value
    products = weights @ A
    if 16 * int(products.min()) <= int(weights @ b):
        raise ValueError('integer multiplier fails to separate the row space')


def solve(matrix):
    if matrix is None:
        return 'excluded', {'empty': True}
    A, b, size = matrix
    for i, (row, bound) in enumerate(zip(A, b)):
        if 16 * int(row.min()) > int(bound):
            return 'excluded', {'weights': [[i, 1]]}
    test = linprog(np.zeros(size), A_ub=A, b_ub=b, A_eq=np.ones((1, size)), b_eq=[16], method='highs')
    if test.success:
        return 'feasible', size
    if test.status != 2:
        return 'solver', test.status
    dual = linprog(np.r_[b, -16], A_ub=np.c_[-A.T, np.ones(size)], b_ub=np.zeros(size),
                   bounds=[(0, 1)] * len(b) + [(None, None)], method='highs')
    if not dual.success:
        return 'dual', dual.status
    values = np.rint(dual.x[:-1] * 10 ** 8).astype(np.int64)
    saved = {'weights': [[i, int(w)] for i, w in enumerate(values) if w]}
    replay(matrix, saved)
    return 'excluded', saved


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('witness', type=Path)
    p.add_argument('--out', type=Path)
    p.add_argument('--replay', action='store_true')
    a = p.parse_args()
    sign = int(a.witness.name.split('-')[0])
    evidence = json.loads(a.witness.read_text())
    model = matrix(sign, evidence)
    if a.replay:
        replay(model, json.loads(a.out.read_text()))
        print(sign, 'replayed', flush=True)
        return
    status, result = solve(model)
    print(sign, status, result if status != 'excluded' else (0 if model is None else model[2]), flush=True)
    if a.out and status == 'excluded':
        a.out.write_text(json.dumps(result, separators=(',', ':')) + '\n')


if __name__ == '__main__':
    main()
