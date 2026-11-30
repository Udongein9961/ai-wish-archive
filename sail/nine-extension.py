"""Enumerate the affine-plane signatures available to an external point.

Point (i,j) has index 3*i+j. A set of points is its nine-bit mask.
Only Python's standard library is required.
"""

from itertools import combinations, product


POINTS = range(9)
FULL = (1 << 9) - 1
LINES = [triple for triple in combinations(POINTS, 3)
         if all(sum(p // scale % 3 for p in triple) % 3 == 0 for scale in (1, 3))]
LINE_MASKS = [sum(1 << p for p in triple) for triple in LINES]


def adjacency(colors):
    return [sum(1 << q for i, line in enumerate(LINES) if colors >> i & 1 and p in line
                for q in line if p != q) for p in POINTS]


def avoids_sail(mask, colors):
    return all((mask & line != line) if colors >> i & 1 else (mask & line != 0)
               for i, line in enumerate(LINE_MASKS))


def partners(red, p, s, t):
    if (s ^ t) >> p & 1:
        return False
    if s >> p & 1:
        return not (s & t & red[p])
    return not (~s & ~t & (FULL ^ red[p] ^ (1 << p)))


def signatures(colors):
    red = adjacency(colors)
    live = [s for s in range(FULL + 1) if avoids_sail(s, colors)]
    while True:
        keep = [s for s in live if all(any(partners(red, p, s, t) for t in live) for p in POINTS)]
        if len(keep) == len(live):
            return keep
        live = keep


def sail_free(colors):
    red = adjacency(colors)
    for i, line in enumerate(LINES):
        for p in POINTS:
            if p not in line and ((red[p] & LINE_MASKS[i] == LINE_MASKS[i])
                                   if colors >> i & 1 else (red[p] & LINE_MASKS[i] == 0)):
                return False
    return True


def affine_line_actions():
    line_index = {line: i for i, line in enumerate(LINES)}
    actions = []
    for a, b, c, d, tx, ty in product(range(3), repeat=6):
        if (a*d-b*c) % 3 == 0:
            continue
        mapping = [3*((a*(p//3)+b*(p%3)+tx)%3) + (c*(p//3)+d*(p%3)+ty)%3 for p in POINTS]
        actions.append([line_index[tuple(sorted(mapping[p] for p in line))] for line in LINES])
    assert len(actions) == 432
    return actions


def orbit_table():
    free = {c for c in range(1 << 12) if sail_free(c)}
    actions = affine_line_actions()
    table = {}
    while free:
        c = min(free)
        orbit = {sum(1 << h[i] for i in range(12) if c >> i & 1) for h in actions}
        orbit |= {4095 ^ d for d in orbit}
        assert orbit <= free
        free -= orbit
        table[c] = (len(orbit), len(signatures(c)))
    return table


def grid_bound():
    colors = 476
    red = adjacency(colors)
    blue = [FULL ^ v ^ (1 << p) for p, v in enumerate(red)]
    live = set(signatures(colors))
    classes = [(b, b | (1 << p)) for p, b in enumerate(blue)]
    assert len(live) == 18 and live == {s for pair in classes for s in pair}
    for p, pair in enumerate(classes):
        for s, t in product(pair, repeat=2):
            inside = [q for q in POINTS if partners(red, q, s, t)]
            assert inside == ([p] if s == t else [])
            for v in live:
                assert s & t & v
                assert (~(s | t | v)) & FULL
    return len(classes)*2


if __name__ == "__main__":
    table = orbit_table()
    assert table == {196: (8,45), 197: (72,49), 199: (216,0),
                     220: (72,40), 221: (216,0), 476: (6,18)}
    print("orbit mask, labeled colorings, external signatures")
    for c, (size, count) in table.items():
        print(c, size, count)
    print("two red and two blue parallel classes: maximum possible host order", 9 + grid_bound())
