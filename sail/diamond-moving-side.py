"""Exact local counts for a root whose neighborhood is partly unknown in the CNF."""
from itertools import combinations


def colored_subsets(state, i, color, edges, triples, pool, formula):
    def edge(x, y, c):
        if state.g[c][x] >> y & 1:
            return True
        if state.g[1 - c][x] >> y & 1:
            return False
        return edges[x][y] if c else -edges[x][y]

    def conjunction(conditions):
        if any(literal is False for literal in conditions):
            return False
        free = [literal for literal in conditions if literal is not True]
        if len(free) < 2:
            return free[0] if free else True
        atom = pool.id()
        formula.extend([[-atom, literal] for literal in free])
        formula.append([atom, *[-literal for literal in free]])
        return atom

    side = {x: edge(i, x, color) for x in range(state.n) if x != i}
    possible = [x for x in side if side[x] is not False]
    triangles = [conjunction([side[x], side[y], edge(x, y, color)]) for x, y in combinations(possible, 2)]
    blocks = [conjunction([side[x] for x in tri]) for tri, c in state.blocks.items() if c != color and i not in tri]
    for variable, (tri, c) in triples.items():
        if c != color and i not in tri:
            blocks.append(conjunction([variable, *[side[x] for x in tri]]))
    return [([v for v in values if type(v) is int], sum(v is True for v in values)) for values in (triangles, blocks)]


if __name__ == "__main__":
    import json
    import runpy
    from collections import Counter
    from pathlib import Path

    here = Path(__file__).resolve().parent
    core = runpy.run_path(str(here / "core-extension-sat.py"))
    profiles = runpy.run_path(str(here / "diamond-root-types.py"))
    witness = json.loads((here / "nine-certificates/n27-r3-b0000-f0/blocks.json").read_text())
    for flip in (0, 1):
        triples = {tuple(sorted(tri)): color ^ flip for tri, color in witness}
        edges = {pair: c for tri, c in triples.items() for pair in combinations(tri, 2)}
        degrees = [sum(c for tri, c in triples.items() if x in tri) for x in range(27)]
        state = core["lib"]["State"](27)
        for tri, c in triples.items():
            if any(x < 4 for x in tri):
                state.block(tri, c)
        N = Counter(degrees)
        hook = profiles["profile_cuts"](N, range(4), 13, binary_large=True, moving_roots=(4, 5, 12))
        def test(st, bs, count, indicators, edge_vars, block_vars, pool, formula, *rest):
            hook(st, bs, count, indicators, edge_vars, block_vars, pool, formula, *rest)
            for (x, y), c in edges.items():
                formula.append([edge_vars[x][y] if c else -edge_vars[x][y]])
            for v, (tri, c) in block_vars.items():
                formula.append([v if triples.get(tuple(tri)) == c else -v])
            for (x, d), v in indicators.items():
                formula.append([v if degrees[x] == d else -v])
        bounds = [(d, d) if x in (0, 1, 2, 3, 4, 5, 12) else (min(N), max(N)) for x, d in enumerate(degrees)]
        f = core["solve"](state, bounds, "glucose4", 0, compile_only=True, profiles=[tuple(N[d] for d in range(14))],
                          profile_roots=6, profile_callback=test)[0]
        with core["Solver"](name="glucose4", bootstrap_with=f) as solver:
            assert solver.solve()
        print("order-27 witness with three partly exposed neighborhoods and both features verified", flip, flush=True)
