"""Regenerate and replay the triangle and four-clique common-neighbor proofs at order 31."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

from pysat.formula import CNF
from pysat.solvers import Solver

from check_rup import check


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[1] / "sail"


def formulas():
    triangle = run_path(str(SAIL / "triangle-common-six.py"))
    cnf, labels = triangle["make"](31, False)
    edges = triangle["E"]
    masks = list(triangle["graphs"](1))
    if len(masks) != 2 or {mask.bit_count() for mask in masks} != {2, 3}:
        raise ValueError("unexpected graph cover for six triangle neighbors")
    for mask in masks:
        units = [[labels[e] if mask >> i & 1 else -labels[e]] for i, e in enumerate(edges)]
        yield f"triangle-{mask}", [*cnf.clauses, *units]

    four = run_path(str(SAIL / "clique-six-overlap.py"))
    with TemporaryDirectory(dir=HERE) as temp:
        for red_pairs in (1, 2):
            path = Path(temp) / str(red_pairs)
            four["search"](31, 1, 0, 1, solver="glucose4", certificate=path,
                           extra_clauses=four["anchor"](31, "same-zero", red_pairs))
            yield f"four-{red_pairs}", CNF(from_file=str(path / "formula.cnf.gz")).clauses


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    path = HERE / "31-common-neighbor-geometry.json.gz"
    if args.replay:
        with gzip.open(path, "rt", encoding="ascii") as stream:
            records = json.load(stream)
    else:
        records = {}
    checked = {}
    for name, formula in formulas():
        if args.replay:
            proof = records[name]
        else:
            with Solver(name="glucose4", bootstrap_with=formula, with_proof=True) as solver:
                if solver.solve() is not False:
                    raise ValueError(f"unexpected satisfiable case: {name}")
                proof = [line for line in solver.get_proof() if not line.startswith("d ")]
            if not proof or proof[-1] != "0":
                proof.append("0")
            records[name] = proof
        check(formula, proof)
        checked[name] = len(proof)
    if set(records) != set(checked):
        raise ValueError("unexpected keys in geometry archive")
    if not args.replay:
        with gzip.open(path, "xt", encoding="ascii") as stream:
            json.dump(records, stream, separators=(",", ":"))
    print(checked, sum(checked.values()), "checked RUP additions", flush=True)


if __name__ == "__main__":
    main()
