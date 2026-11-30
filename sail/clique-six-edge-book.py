"""Generate or independently replay the order-33 (9,8) six-clique edge reduction."""
import argparse
import gzip
import json
import runpy
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path

here = Path(__file__).parent
edge = runpy.run_path(str(here / "clique-six-edge.py"))
book = runpy.run_path(str(here / "six-clique-proofbook.py"))


def branches():
    for i, (k, masks, blue) in enumerate(edge["cases"](9, 8)):
        if not any(masks) and not blue:
            continue
        refine = sum(mask.bit_count() for mask in masks) == 1 and not blue
        covers = edge["mate_covers"](9, 8, k, masks, blue) if refine else [()]
        for j, cover in enumerate(covers):
            yield (i, j), (9, 8, k, masks, blue, False, cover)


def check_cover():
    shapes = list(edge["cases"](9, 8))
    assert Counter((k, sum(bool(m) for m in masks)) for k, masks, _ in shapes) == {
        (7, 0): 2, (8, 0): 4, (8, 1): 6, (8, 2): 6, (8, 3): 4}
    # Independent coverage test on all 7*6*5 injections in the only refined
    # shape. The matching fixes A[0], H[0] and permits arbitrary permutations
    # on the other three A points and the other two H points.
    pairs_a = list(combinations(range(4), 2))
    pairs_h = list(combinations(range(3), 2))
    seen = set()
    representatives = list(edge["mate_covers"](9, 8, 8, (1, 0, 0), ()))
    assert len(representatives) == 22
    for rep in representatives:
        orbit = set()
        for aa in permutations(range(1, 4)):
            for hh in permutations(range(1, 3)):
                a, h = (0,) + aa, (0,) + hh
                transformed = {}
                for (u, v), label in rep:
                    if label < 6:
                        i, j = pairs_a[label]
                        label = pairs_a.index(tuple(sorted((a[i], a[j]))))
                    transformed[tuple(sorted((h[u], h[v])))] = label
                orbit.add(tuple(transformed[e] for e in pairs_h))
        assert orbit.isdisjoint(seen)
        seen.update(orbit)
    assert seen == set(permutations(range(7), 3))


def verify(args, expected, budget):
    try:
        state, bounds, swaps = edge["anchor"](*args)
    except edge["lib"]["Impossible"] as err:
        return ["fixed", str(err)]
    sym = swaps + edge["edge_lib"]["free_transpositions"](state, bounds)
    formula, _, _ = edge["host"]["solve"](state, bounds, "glucose4", 0,
                                          clique_cuts=True, compile_only=True, symmetries=sym)
    if expected is None:
        with book["Solver"](name="glucose4", bootstrap_with=formula, with_proof=True) as solver:
            solver.conf_budget(budget)
            result = solver.solve_limited()
            if result is not False:
                raise RuntimeError(f"Glucose result {result} under conflict budget {budget}")
            lines = []
            for row in solver.get_proof() or ():
                if not row.startswith("d "):
                    lines.append(row)
                    if row.strip() == "0":
                        break
            if not lines or lines[-1].strip() != "0":
                lines.append("0")
    else:
        assert expected[0] == "RUP"
        lines = expected[1]
    book["check"](formula, lines)
    return ["RUP", lines]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--replay", action="store_true")
    p.add_argument("--budget", type=int, default=200000)
    a = p.parse_args()
    check_cover()
    work = a.archive if a.replay else a.archive.with_suffix(".partial")
    if not a.replay and a.archive.exists():
        p.error("completed archive exists")
    counts = Counter()
    additions = 0
    with gzip.open(work, "rt" if a.replay else "xt", encoding="ascii") as f:
        for key, args in branches():
            row = json.loads(next(f)) if a.replay else None
            result = verify(args, row[1] if row else None, a.budget)
            if row:
                assert row == [list(key), result]
            else:
                print(json.dumps([key, result], separators=(",", ":")), file=f, flush=True)
            counts[result[0]] += 1
            additions += len(result[1]) if result[0] == "RUP" else 0
            print(key, result[0], dict(counts), additions, flush=True)
        if a.replay:
            assert not f.readline()
    if not a.replay:
        work.rename(a.archive)
