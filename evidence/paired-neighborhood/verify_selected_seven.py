"""Replay exact exterior separations for the selected seven-pair bound."""

import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import gzip
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

from paired_completion import pair_bounds
from seven_pair_catalog import MATES, POINTS, named_catalog, pair, template_edges


PAIRS = tuple(combinations(POINTS, 2))
FULL = (1 << len(POINTS)) - 1


def cases():
    for sign, graphs in named_catalog().items():
        signed = template_edges(sign)
        for deleted, packing, _ in graphs:
            red = MATES | {edge for i, edge in enumerate(signed) if not deleted >> i & 1}
            yield sign, deleted, red, packing


def mapping(a, b):
    """An explicit permutation preserving marked pairs, red edges and blue blocks."""
    red_a, pack_a = a[2:]
    red_b, pack_b = b[2:]
    if len(red_a) != len(red_b):
        return None

    def labels(red, packing):
        return [(sum(x in edge for edge in red), sum(x in block for block in packing)) for x in POINTS]

    labels_a, labels_b = labels(red_a, pack_a), labels(red_b, pack_b)
    assigned, used = {}, set()
    order = sorted(range(7), key=lambda i: -sum(labels_a[x][0] for x in (2 * i, 2 * i + 1)))

    def match(k):
        if k == 7:
            if {tuple(sorted(assigned[j] for j in t)) for t in pack_a} == set(pack_b):
                return [assigned[j] for j in POINTS]
            return None
        x = 2 * order[k]
        for y in POINTS:
            if y // 2 in used or labels_a[x] != labels_b[y] or labels_a[x ^ 1] != labels_b[y ^ 1]:
                continue
            if any((pair(u, v) in red_a) != (pair(c, d) in red_b)
                   for u, c in ((x, y), (x ^ 1, y ^ 1)) for v, d in assigned.items()):
                continue
            assigned.update({x: y, x ^ 1: y ^ 1})
            used.add(y // 2)
            answer = match(k + 1)
            if answer is not None:
                return answer
            used.remove(y // 2)
            del assigned[x], assigned[x ^ 1]
        return None

    return match(0)


def representatives():
    chosen = []
    for index, row in enumerate(cases()):
        for entry in chosen:
            image = mapping(row, entry['case'])
            if image is not None:
                entry['copies'].append((index, image))
                break
        else:
            chosen.append(dict(index=index, case=row, copies=[(index, list(POINTS))]))
    return chosen


def bits(vertices):
    return sum(1 << v for v in vertices)


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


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

def model(order, red_edges, packing, extra_red):
    exterior = order - 15
    min_degree = 5 if order == 31 else 6
    through = (order - 1) // 2
    degrees = range(min_degree, 11)
    red = [bits(y if x == i else x for x, y in red_edges if i in (x, y)) for i in POINTS]
    blue = [FULL ^ row ^ (1 << i) for i, row in enumerate(red)]
    neighbor = [blue, red]
    blocked = MATES | {edge for triple in packing for edge in combinations(triple, 2)}
    outstanding = tuple(edge for edge in PAIRS if edge not in blocked)
    packing_masks = [bits(triple) for triple in packing]
    bounds_by_color = pair_bounds(red, order)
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
        for opposite, bounds in enumerate(bounds_by_color):
            lower, upper = bounds[edge]
            matrix.row(("pair", edge, opposite), lower, None if opposite else upper)
    for edge in outstanding:
        matrix.row(("cover", edge), 1, 1)
    for x in POINTS:
        matrix.row(("red degree", x), 0, 0)
        matrix.row(("one degree", x), 1, 1)
        for d in degrees:
            count = 2 * d - 1 - red[x].bit_count()
            if 0 <= count <= exterior:
                matrix.column({("one degree", x): 1, ("red degree", x): -count})

    residual_types = defaultdict(set)
    root_masks = set()
    for mask in range(FULL + 1):
        if any(not mask & triple for triple in packing_masks):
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
                if any((neighbor[k][x] & signatures[k]).bit_count() + (k and c) > total[k]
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
                    choices.append(subset)
                if not all(choices):
                    continue
                state = (c, mask, d)
                terms = Counter({"red exterior" if c else "blue exterior": 1})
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


def certify(matrix, order, weights):
    multipliers = {}
    target = 0
    for row, weight in weights:
        if type(row) is not int or type(weight) is not int or row in multipliers:
            raise ValueError("Invalid certificate row or multiplier")
        if not 0 <= row < len(matrix.bounds) or not weight:
            raise ValueError("Certificate refers to a missing row or uses a zero multiplier")
        lower, upper = matrix.bounds[row]
        bound = upper if weight > 0 else lower
        if bound is None:
            raise ValueError("Certificate uses an absent side of a row")
        multipliers[row] = weight
        target += weight * bound
    columns = Counter()
    for row, column, value in zip(*matrix.values):
        if row in multipliers:
            columns[column] += multipliers[row] * value
    cap = order * (order - 1) // 2
    margin = target + cap * sum(-value for value in columns.values() if value < 0)
    if margin >= 0:
        raise ValueError(f"Nonnegative certificate upper bound: {margin}")
    return margin


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--order", type=int, choices=(31, 33))
    cli.add_argument("--extra-leaves", type=int, choices=(0, 2, 4, 6))
    options = cli.parse_args()
    catalog = representatives()
    if sorted(len(record["copies"]) for record in catalog) != [2] * 8 + [4] * 2:
        raise ValueError("Unexpected isomorphism cover of the local catalog")
    data = Path(__file__).resolve().with_name("selected-seven-certificates.json.gz")
    with gzip.open(data, "rt", encoding="ascii") as stream:
        weights = json.load(stream)
    orders = (31, 33) if options.order is None else (options.order,)
    extras = (0, 2, 4, 6) if options.extra_leaves is None else (options.extra_leaves,)
    for n in orders:
        for extra in extras:
            margins = []
            for record in catalog:
                _, _, red, packing = record["case"]
                key = f"{n}-{extra}-{record['index']}"
                margins.append(certify(model(n, red, packing, extra), n, weights[key]))
            print(f"Order {n}, {extra} additional red leaves: "
                  f"{len(margins)} exact separations, largest upper bound {max(margins)}", flush=True)


if __name__ == "__main__":
    main()
