"""Necessary linear conditions for extending a seventeen-block paired neighborhood."""

import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import warnings

import numpy as np
from scipy.optimize import OptimizeWarning, linprog
from scipy.sparse import coo_matrix, vstack

from native_seven import MATES, POINTS, representatives


ROOT = next(parent for parent in Path(__file__).resolve().parents
            if (parent / "sail/seven-side-pair-lists31.py").is_file())
PAIRS = tuple(combinations(POINTS, 2))
FULL = (1 << len(POINTS)) - 1


def bits(vertices):
    return sum(1 << v for v in vertices)


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def make_pair_bounds(adj, order, cap=10):
    path = ROOT / "sail/seven-side-pair-lists31.py"
    text = path.read_text().replace("(7 if order==31 else 8)-len(common)", f"{cap}-len(common)")
    lib = {"__name__": "side_pair_bounds"}
    exec(compile(text, path, "exec"), lib)
    return [lib["external_bounds"](adj, opposite=opposite, order=order) for opposite in (False, True)]


def matchings(edges, minimum, maximum):
    def grow(start, used, selection):
        if minimum <= len(selection) <= maximum:
            yield selection
        if len(selection) == maximum:
            return
        for i in range(start, len(edges)):
            edge = edges[i]
            mask = bits(edge)
            if not mask & used:
                yield from grow(i + 1, used | mask, (*selection, edge))

    if maximum >= minimum:
        yield from grow(0, 0, ())


def completion_partition(edges, neighbor):
    conflicts = []
    for edge in edges:
        a, b = edge
        conflicts.append(bits(i for i, other in enumerate(edges) if edge != other and (
            a in other or b in other or any(neighbor[x] & bits(other) == bits(other) for x in edge)
            or any(neighbor[x] & bits(edge) == bits(edge) for x in other))))
    indices = {edge: i for i, edge in enumerate(edges)}

    @lru_cache(maxsize=None)
    def accepts(selected, limit):
        pending = ((1 << len(edges)) - 1) & ~bits(indices[edge] for edge in selected)
        budget = 128

        def place(todo, occupied):
            nonlocal budget
            open_slots = limit - len(occupied)
            if todo.bit_count() <= open_slots:
                return True
            budget -= 1
            if not budget:
                # Retain an unresolved possibility in the exterior relaxation.
                return True
            i = max(vertices(todo), key=lambda v: (
                sum(bool(conflicts[v] & current) for current in occupied),
                (conflicts[v] & todo).bit_count(),
            ))
            bit = 1 << i
            for k, assigned in enumerate(occupied):
                if conflicts[i] & assigned:
                    continue
                changed = (*occupied[:k], assigned | bit, *occupied[k + 1:])
                if place(todo ^ bit, changed):
                    return True
            return bool(open_slots and place(todo ^ bit, (*occupied, bit)))

        return place(pending, ())

    return accepts


class Matrix:
    def __init__(self):
        self.indices = {}
        self.bounds = []
        self.values = ([], [], [])
        self.width = 0

    def row(self, key, lower, upper):
        if key in self.indices:
            raise ValueError(f"Duplicate row {key}")
        self.indices[key] = len(self.bounds)
        self.bounds.append((lower, upper))

    def column(self, terms):
        rows, cols, data = self.values
        for key, value in terms.items():
            if value:
                rows.append(self.indices[key])
                cols.append(self.width)
                data.append(value)
        self.width += 1

    def sparse(self):
        rows, columns, data = self.values
        return coo_matrix((data, (rows, columns)), shape=(len(self.bounds), self.width)).tocsr()


def model(order, red_edges, packing, extra_red, packing_range=None, codegree_cap=10,
          degree_class_totals=None, filter_packings=False):
    exterior = order - 15
    min_degree = 5 if order == 31 else 6
    through = (order - 1) // 2
    degrees = range(min_degree, 11) if degree_class_totals is None else sorted(degree_class_totals)
    red = [bits(y if x == i else x for x, y in red_edges if i in (x, y)) for i in POINTS]
    blue = [FULL ^ row ^ (1 << i) for i, row in enumerate(red)]
    neighbor = [blue, red]
    blocked = MATES | {edge for triple in packing for edge in combinations(triple, 2)}
    outstanding = tuple(edge for edge in PAIRS if edge not in blocked)
    packing_masks = [bits(triple) for triple in packing]
    candidates = []
    if packing_range is not None:
        candidates = [(t, bits(t)) for t in combinations(POINTS, 3)
                      if all(edge not in red_edges for edge in combinations(t, 2))
                      and all(blue[x] & bits(t) != bits(t) for x in POINTS)]
    if filter_packings:
        if packing_range is None:
            raise ValueError("Packing compatibility needs an internal block lower bound")
        use = defaultdict(int)
        compatibility = []
        for i, (triple, tmask) in enumerate(candidates):
            for edge in combinations(triple, 2):
                use[edge] |= 1 << i
            compatibility.append(bits(j for j, (_, umask) in enumerate(candidates)
                                      if (tmask & umask).bit_count() <= 1))

        @lru_cache(maxsize=150000)
        def supports_pack(allowed, left):
            if not left:
                return True
            if allowed.bit_count() < left:
                return False
            v = max(vertices(allowed), key=lambda j: (allowed & compatibility[j]).bit_count())
            rem = allowed ^ (1 << v)
            return (supports_pack(rem & compatibility[v], left - 1) or supports_pack(rem, left))
    pair_bounds = make_pair_bounds(red, order, codegree_cap)
    matrix = Matrix()
    matrix.row("red exterior", extra_red, extra_red)
    matrix.row("blue exterior", exterior - extra_red, exterior - extra_red)
    group_sizes = (exterior - extra_red, extra_red)
    for a, b in combinations_with_replacement((0, 1), 2):
        if a != b:
            limits = (group_sizes[a] * group_sizes[b],) * 2
        else:
            size = group_sizes[a]
            same_color = size * size // 4 - size // 2
            opposite_color = size * (size - 1) // 2 - size // 2
            limits = (opposite_color, same_color) if a else (same_color, opposite_color)
        for k, limit in enumerate(limits):
            matrix.row(("outside pairs", a, b, k), None, limit)
    for edge in PAIRS:
        for opposite, bounds in enumerate(pair_bounds):
            matrix.row(("pair", edge, opposite), *bounds[edge] if not opposite else (bounds[edge][0], None))
    for edge in outstanding:
        matrix.row(("cover", edge), 1, 1)
    if packing_range is not None:
        matrix.row("packing count", *packing_range)
        for triple, mask in candidates:
            guard = ("observer", mask)
            matrix.row(guard, None, exterior)
            terms = Counter({"packing count": 1, guard: exterior})
            for edge in combinations(triple, 2):
                terms[("cover", edge)] += 1
            matrix.column(terms)
    if degree_class_totals is not None:
        if sum(near for near, _ in degree_class_totals.values()) != len(POINTS):
            raise ValueError("Wrong leaf population")
        if sum(far for _, far in degree_class_totals.values()) != exterior:
            raise ValueError("Wrong exterior population")
        for d, (near, far) in degree_class_totals.items():
            matrix.row(("leaf degree", d), near, near)
            matrix.row(("exterior degree", d), far, far)
    for x in POINTS:
        matrix.row(("red degree", x), 0, 0)
        matrix.row(("one degree", x), 1, 1)
        for d in degrees:
            if codegree_cap < 10 and d < red[x].bit_count():
                continue
            count = 2 * d - 1 - red[x].bit_count()
            if 0 <= count <= exterior:
                terms = {("one degree", x): 1, ("red degree", x): -count}
                if degree_class_totals is not None:
                    terms["leaf degree", d] = 1
                matrix.column(terms)

    residual_types = defaultdict(set)
    root_masks = set()
    for mask in range(FULL + 1):
        if any(not mask & triple for triple in packing_masks):
            continue
        if filter_packings:
            usable = bits(i for i, (_, triple) in enumerate(candidates) if mask & triple)
            if not supports_pack(usable, packing_range[0]):
                continue
        signatures = (FULL ^ mask, mask)
        red_to_root_possible = all(mask & bits(edge) != bits(edge) for edge in MATES)
        multiplicities = [row.bit_count() for row in signatures]
        allowed_edges = [[], []]
        for x, y in outstanding:
            c = int((x, y) in red_edges)
            if signatures[c] >> x & signatures[c] >> y & 1 and not (
                    signatures[c] & neighbor[c][x] & neighbor[c][y]):
                allowed_edges[c].append((x, y))
        red_tasks = [edge for edge in outstanding if edge in red_edges and mask & bits(edge) == bits(edge)]
        red_partition = completion_partition(red_tasks, red)

        for c in (0, 1):
            if c and (not extra_red or not red_to_root_possible):
                continue
            for d in degrees:
                total = (through - d, d)
                available = [2 * total[k] - multiplicities[k] - (2 if c == k else 0) for k in (0, 1)]
                if min(available) < 0 or sum(available) != exterior - 2:
                    continue
                if codegree_cap < 10 and not extra_red and available[0] + 1 > min(total[0], codegree_cap):
                    continue
                if any((neighbor[k][x] & signatures[k]).bit_count() + (k and c) > min(total[k], codegree_cap)
                       for k in (0, 1) for x in vertices(signatures[k])):
                    continue
                choices = []
                for k in (0, 1):
                    minimum = max(0, (multiplicities[k] - available[k] + 1) // 2)
                    other_side = exterior - extra_red if c else extra_red
                    maximum = min(multiplicities[k] // 2, (multiplicities[k] - available[k]) // 2 + other_side
                                  if c == k else multiplicities[k] // 2)
                    eligible = allowed_edges[k] if c == 0 or k == 0 else ()
                    subset = list(matchings(eligible, minimum, maximum))
                    if k == 1:
                        subset = [selection for selection in subset
                                  if red_partition(selection, available[0] + (c == 0))]
                    elif filter_packings:
                        allowed = []
                        for selection in subset:
                            left = usable
                            for edge in selection:
                                left &= ~use[edge]
                            if supports_pack(left, packing_range[0]):
                                allowed.append(selection)
                        subset = allowed
                    choices.append(subset)
                if not all(choices):
                    continue
                state = (c, mask, d)
                terms = Counter({"red exterior" if c else "blue exterior": 1})
                if degree_class_totals is not None:
                    terms["exterior degree", d] += 1
                for _, block_mask in candidates:
                    if not mask & block_mask:
                        terms[("observer", block_mask)] += 1
                for edge in PAIRS:
                    x, y = edge
                    if (mask >> x ^ mask >> y) & 1 == 0:
                        terms[("pair", edge, int((mask >> x & 1) != ((x, y) in red_edges)))] += 1
                labels = []
                for x in POINTS:
                    k = mask >> x & 1
                    label = (c, signatures[k] & neighbor[k][x])
                    row = ("residual", x, k, label)
                    labels.append(row)
                    if label not in residual_types[x, k]:
                        residual_types[x, k].add(label)
                        matrix.row(row, 0, 0)
                    terms[row] += 1
                    if k:
                        terms[("red degree", x)] += 1
                if c:
                    row = ("root mate", mask)
                    if mask not in root_masks:
                        root_masks.add(mask)
                        matrix.row(row, 0, 0)
                    terms[row] += 1
                # Subtract the cross edges already covered at a point by its
                # blocks with two leaves in the selected neighborhood.
                for k in (0, 1):
                    match_row = ("matching", state, k)
                    matrix.row(match_row, 0, 0)
                    terms[match_row] = -1
                    for matching in choices[k]:
                        match_terms = Counter({match_row: 1})
                        for edge in matching:
                            match_terms[("cover", edge)] += 1
                            for x in edge:
                                match_terms[labels[x]] -= 1
                        matrix.column(match_terms)
                matrix.column(terms)

    for (x, k), seen in residual_types.items():
        for a, b in combinations_with_replacement(sorted(seen), 2):
            if a[1] & b[1] or (k and a[0] and b[0]):
                continue
            terms = Counter({("outside pairs", a[0], b[0], k): 1})
            terms[("residual", x, k, a)] -= 1
            terms[("residual", x, k, b)] -= 1
            matrix.column(terms)
    for a, b in combinations_with_replacement(sorted(root_masks), 2):
        if a & b:
            continue
        matrix.column({("root mate", a): -2} if a == b else {("root mate", a): -1, ("root mate", b): -1})
    return matrix


def certify(matrix, order, path, replay=False, seconds=15):
    mat = matrix.sparse()
    print(mat.shape, mat.nnz, flush=True)
    cap = order * (order - 1) // 2

    def check(weights):
        costs = Counter()
        rhs = 0
        for row, w in weights:
            l, h = matrix.bounds[row]
            rhs += w * (h if w > 0 else l)
            start, end = mat.indptr[row:row + 2]
            for j, a in zip(mat.indices[start:end], mat.data[start:end]):
                costs[int(j)] += w * int(a)
        return rhs + cap * sum(-v for v in costs.values() if v < 0)

    if replay:
        weights = json.loads(path.read_text())
        margin = check(weights)
        if margin >= 0:
            raise ValueError(f"Invalid integer certificate at {path}")
        return len(weights), margin

    row_map = [(i, sign) for i, (l, h) in enumerate(matrix.bounds)
               for sign, side in ((1, h), (-1, l)) if side is not None]
    indices, signs = np.array(row_map).T
    coeff = mat[indices].multiply(signs[:, None])
    upper = [sign * matrix.bounds[i][sign == 1] for i, sign in row_map]
    dual = linprog(np.ones(len(row_map)), A_ub=vstack((-coeff.T, coo_matrix([upper]))),
                   b_ub=np.r_[np.zeros(mat.shape[1]), -1], method="highs",
                   options={"time_limit": seconds, "threads": 1})
    if not dual.success:
        return dual.message
    for scale in (10**8, 10**10, 10**12, 10**14):
        weight = Counter()
        for (i, sign), v in zip(row_map, dual.x):
            weight[i] += sign * round(scale * v)
        weights = [[i, w] for i, w in sorted(weight.items()) if w]
        margin = check(weights)
        if margin < 0:
            path.write_text(json.dumps(weights, separators=(",", ":")) + "\n")
            return len(weights), margin
    raise ValueError(f"Could not round an integer certificate at {path}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("order", type=int, choices=(31, 33))
    cli.add_argument("extra_red", type=int, choices=(0, 2, 4, 6))
    cli.add_argument("--slice", nargs=2, type=int, default=(0, 1))
    cli.add_argument("--indices", nargs="+", type=int)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--previous", type=Path)
    cli.add_argument("--replay", action="store_true")
    cli.add_argument("--resume", action="store_true")
    cli.add_argument("--seconds", type=float, default=15)
    opt = cli.parse_args()
    warnings.simplefilter("ignore", OptimizeWarning)
    opt.archive.mkdir(parents=True, exist_ok=True)
    start, stride = opt.slice
    for entry in representatives()[start::stride]:
        index = entry["index"]
        if opt.indices is not None and index not in opt.indices:
            continue
        path = opt.archive / f"{opt.order}-{opt.extra_red}-{index}.json"
        if opt.resume and path.is_file():
            continue
        _, _, red, pack = entry["case"]
        matrix = model(opt.order, red, pack, opt.extra_red)
        old = opt.previous / path.name if opt.previous else None
        if old and old.is_file():
            try:
                result = certify(matrix, opt.order, old, True, opt.seconds)
            except (IndexError, TypeError, ValueError):
                pass
            else:
                path.write_bytes(old.read_bytes())
                print(opt.order, opt.extra_red, index, result, "replayed", flush=True)
                continue
        result = certify(matrix, opt.order, path, opt.replay, opt.seconds)
        print(opt.order, opt.extra_red, index, result, flush=True)


if __name__ == "__main__":
    main()
