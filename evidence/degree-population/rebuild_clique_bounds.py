"""Regenerate and check the small common-neighbor refutations."""

import argparse
import gzip
import json
from itertools import combinations
from pathlib import Path
import runpy

from pysat.formula import CNF
from pysat.solvers import Solver


ROOT = Path(__file__).resolve().parents[2] / "sail"


def triangle(order, special, directory, replay=False):
    source = runpy.run_path(str(ROOT / "triangle-common-six.py"))
    check = runpy.run_path(str(ROOT / "six-clique-proofbook.py"))["check"]
    cnf, ids = source["make"](order, special)
    edges = source["E"]
    cases = source["graphs"](1 if order == 31 or special else 3)
    arguments = []
    for shape in cases:
        present = [edge for i, edge in enumerate(edges) if shape >> i & 1]
        units = [ids[edge] if edge in present else -ids[edge] for edge in edges]
        units.append(ids[("r", *present[0])][0])
        if len(present) == 6:
            triangles = [trip for trip in combinations(range(6), 3)
                         if all(edge in present for edge in combinations(trip, 2))]
            if len(triangles) == 2 and set(triangles[0]).isdisjoint(triangles[1]):
                for trip in triangles:
                    for j, edge in enumerate(combinations(trip, 2)):
                        units.append(ids[("r", *edge)][j])
        arguments.append((shape, units))
    additions = 0
    for shape, units in arguments:
        clauses = cnf.clauses + [[v] for v in units]
        path = directory / f"triangle-{order}-{int(special)}-{shape}.json.gz"
        if replay:
            trace = json.loads(gzip.decompress(path.read_bytes()))
            check(clauses, trace)
            additions += len(trace)
            continue
        with Solver(name="glucose4", bootstrap_with=clauses, with_proof=True) as solver:
            solver.conf_budget(650000)
            result = solver.solve_limited()
            if result is not False:
                raise RuntimeError((order, special, shape, result))
            trace = [r for r in solver.get_proof() if not r.startswith("d ")]
        if not trace or trace[-1] != "0":
            trace.append("0")
        check(clauses, trace)
        additions += len(trace)
        path.write_bytes(gzip.compress(json.dumps(trace, separators=(",", ":")).encode("ascii"), mtime=0))
    print(order, "triangle", special, len(arguments), additions, flush=True)


def four(order, directory, replay):
    from check_rup import check

    overlap = runpy.run_path(str(ROOT / "clique-six-overlap.py"))
    candidates = [(1, "same-zero"), (2, "same-zero")]
    if order == 33:
        candidates += [(1, "same-one"), (2, "same-one"), (2, "different")]
    total = 0
    for edges, branch in candidates:
        folder = directory / f"four-{order}-{edges}-{branch}"
        anchor = overlap["anchor"](order, branch, edges)
        if not replay and not folder.is_dir():
            overlap["search"](order, 1, 0, 160000, solver="glucose4", certificate=folder,
                              extra_clauses=anchor)
        formula = overlap["search"](order, 1, 0, 0, extra_clauses=anchor, compile_only=True)
        original = folder / "formula.cnf.gz"
        if original.exists() and CNF(from_file=str(original)).clauses != formula:
            raise ValueError(f"Reconstructed CNF differs for {folder.name}")
        with gzip.open(folder / "proof.drat.gz", "rt", encoding="ascii") as stream:
            proof = [line.strip() for line in stream if not line.startswith("d ")]
        check(formula, proof)
        total += len(proof)
        print(folder.name, len(proof), "checked RUP additions", flush=True)
    print(order, "four-clique", len(candidates), total, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("subject", choices=("triangle", "four"))
    cli.add_argument("order", type=int, choices=(31, 33))
    cli.add_argument("--special", action="store_true")
    cli.add_argument("--replay", action="store_true", help="regenerate formulas and replay existing certificates")
    args = cli.parse_args()
    dest = Path(__file__).parent / "clique-bound-proofs"
    dest.mkdir(exist_ok=True)
    if args.subject == "triangle":
        triangle(args.order, args.special, dest, args.replay)
    else:
        four(args.order, dest, args.replay)
