"""Split the two remaining universal nine-nine edge graphs by four root degrees."""

import argparse
import gzip
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import runpy

from pysat.card import CardEnc
from pysat.formula import IDPool

from rebuild_diamond_edge import catalog
from rebuild_triangle_cycle import trial


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[2] / "sail"
DEGREES = list(combinations_with_replacement(range(6, 9), 2))


def shape_details(g):
    diamonds = [set(vs) for vs in combinations(range(len(g)), 4)
                if sum(g[u] >> v & 1 for u, v in combinations(vs, 2)) == 5]
    if len(diamonds) != 1:
        raise ValueError("Expected exactly one ordinary diamond")
    core = diamonds[0]
    rest = set(range(len(g))) - core
    red_roots = sorted(v for v in core if sum(g[v] >> u & 1 for u in core) == 3)
    blue_ends = sorted(core - set(red_roots))
    a, b = red_roots
    if any((g[a] >> v & 1) != (g[b] >> v & 1) for v in range(len(g)) if v not in (a, b)):
        raise ValueError("The remaining universal roots are asymmetric")
    if any(g[u] >> v & 1 for u in red_roots for v in rest):
        raise ValueError("A remaining universal root sees a common free point in red")
    if not any(all(not (g[v] >> u & 1) for u in blue_ends) for v in rest):
        raise ValueError("Missing seventh common blue neighbor of the exceptional edge")
    return red_roots, blue_ends, rest


def split_rows(rest, degree):
    private = sorted({10 + u for u in rest} | {24, 25})
    return [row for row in combinations(private, degree - 5) if 25 not in row or 24 in row]


def formula(kit, g, degrees, populations, row):
    red_roots, blue_ends, rest = shape_details(g)
    state, bounds = kit["old"]["anchor"](33, g, 9, 9, False)
    for u, d in zip(red_roots, degrees):
        bounds[3 + u] = (d, d)
    for u in blue_ends:
        bounds[3 + u] = (6, 9)
    private = (sorted({10 + u for u in rest} | {24, 25}), sorted({17 + u for u in rest} | {26, 27}))
    if row is not None:
        for v in private[0]:
            state.paint(3 + red_roots[0], v, int(v in row))
    state.propagate(bounds)
    kit["support"](state, bounds, kit["lib"]["Impossible"])
    cnf, edges, _ = kit["host"]["solve"](state, bounds, "glucose4", 0, compile_only=True,
                                          maximum_codegree=8, clique_cuts=True, maximal_links=4,
                                          tight_four=True, seven_cap=True, profiles=populations, profile_roots=2)
    pool = IDPool(start_from=1 + max(abs(v) for row in cnf for v in row))
    for u, d in zip(red_roots, degrees):
        root = 3 + u
        for side in private:
            needed = d - 5 - sum(state.g[1][root] >> v & 1 for v in side)
            choices = [edges[root][v] for v in side if not ((state.g[0][root] | state.g[1][root]) >> v & 1)]
            cnf.extend(CardEnc.equals(choices, bound=needed, vpool=pool).clauses if 0 <= needed <= len(choices) else [[]])
    return cnf


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("graph", type=int, choices=(38, 42))
    cli.add_argument("index", type=int, choices=range(len(DEGREES)))
    cli.add_argument("--seconds", type=float, default=130)
    cli.add_argument("--budget", type=int, default=110000)
    cli.add_argument("--row", type=int, choices=range(7))
    cli.add_argument("--replay", action="store_true")
    args = cli.parse_args()
    kit = runpy.run_path(str(SAIL / "near-clique-edge.py"))
    checker = runpy.run_path(str(SAIL / "six-clique-proofbook.py"))
    g = catalog(kit, 9, 9, 8)[args.graph]
    degrees = DEGREES[args.index]
    row = None
    if args.row is not None:
        _, _, rest = shape_details(g)
        rows = split_rows(rest, degrees[0])
        if args.row >= len(rows):
            cli.error("row outside the degree slice")
        row = rows[args.row]
    source = json.loads((HERE.parent / "33-published-local-caps.json").read_text())["signedProfiles"]
    populations = sorted({(0,) * 6 + tuple(row.get(str(16 - d if flip else d), 0) for d in range(6, 11))
                          for row in source for flip in (False, True)})
    name = f"diamond-four-root-{args.graph}-{args.index}"
    if row is not None:
        name += f"-left-{args.row}"
    path = HERE / f"{name}.json.gz"
    if args.replay:
        saved = json.loads(gzip.decompress(path.read_bytes()))
        if saved[:3] != [args.graph, list(g), list(degrees)]:
            raise ValueError("Incorrect rooted graph in stored proof")
        if row is not None and saved[3] != list(row):
            raise ValueError("Incorrect left row in stored proof")
    try:
        formula_rows = formula(kit, g, degrees, populations, row)
    except kit["lib"]["Impossible"] as exc:
        proof = "propagation: " + str(exc)
        if args.replay and saved[-1] != proof:
            raise ValueError("Mismatched propagation contradiction")
    else:
        if args.replay:
            proof = saved[-1]
        else:
            proof, status = trial(formula_rows, checker["Solver"], args.seconds, args.budget, "glucose42")
            if proof is None:
                print(args.graph, degrees, status)
                raise SystemExit(1)
        checker["check"](formula_rows, proof)
    if not args.replay:
        record = [args.graph, g, degrees] + ([row] if row is not None else []) + [proof]
        path.write_bytes(gzip.compress(json.dumps(record, separators=(",", ":")).encode("ascii"), mtime=0))
    print(args.graph, degrees, row, len(proof) if isinstance(proof, list) else proof, flush=True)


if __name__ == "__main__":
    main()
