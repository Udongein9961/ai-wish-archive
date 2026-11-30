"""Restore the missing order-33 triangle-common-neighborhood cycle proofs."""

import argparse
import gzip
import json
from pathlib import Path
import runpy
from threading import Timer


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[2] / "sail"


def read_book(book, jobs):
    records = {}
    if book.exists():
        with gzip.open(book, "rt", encoding="ascii") as source:
            for key, row, proof in map(json.loads, source):
                if key not in jobs or jobs[key] != tuple(row) or key in records:
                    raise ValueError(f"Invalid proof record {key} in {book}")
                records[key] = proof
    return records


def trial(formula, solver_class, seconds, budget, backend="glucose4"):
    with solver_class(name=backend, bootstrap_with=formula, with_proof=True) as solver:
        solver.conf_budget(budget)
        timer = Timer(seconds, solver.interrupt)
        timer.start()
        try:
            status = solver.solve_limited(expect_interrupt=True)
        finally:
            timer.cancel()
            timer.join()
        if status is not False:
            return None, "SAT" if status else "budget"
        proof = []
        for clause in solver.get_proof() or []:
            if not clause.startswith("d "):
                proof.append(clause)
            if clause == "0":
                break
        if not proof or proof[-1] != "0":
            proof.append("0")
        return proof, "RUP"


def append(book, key, row, proof, phase):
    record = [key, row, proof]
    if phase == "cubes":
        record = [0, 2, *record]
    with gzip.open(book, "at", encoding="ascii") as output:
        output.write(json.dumps(record, separators=(",", ":")) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("cubes", "closure"))
    parser.add_argument("--slice", nargs=2, type=int, default=(0, 1))
    parser.add_argument("--seconds", type=float, default=45)
    parser.add_argument("--budget", type=int, default=18000)
    parser.add_argument("--replay", action="store_true")
    options = parser.parse_args()
    residue, modulus = options.slice
    required_modulus = 2 if options.phase == "cubes" else 4
    if modulus != required_modulus or not 0 <= residue < modulus:
        parser.error(f"{options.phase} requires a residue modulo {required_modulus}")

    historical_cubes = runpy.run_path(str(SAIL / "common-cycle-cubes.py"))
    if options.phase == "cubes":
        key, edges, rows = historical_cubes["setup"](0, 2)
        if len(rows) != 29 or [rows[i] for i in (0, 3, 6)] != [(8, 9), (8, 13), (8, 24)]:
            raise ValueError("Adjacent-mate orbit catalog has changed")
        candidates = [i for i in range(len(rows)) if i not in (0, 3, 6)]
        book = HERE / f"common-cycle-cubes-0-{residue}.jsonl.gz"
        jobs = {i: rows[i] for i in candidates if i % modulus == residue}
        records = {}
        if book.exists():
            with gzip.open(book, "rt", encoding="ascii") as source:
                for anchor, depth, i, row, proof in map(json.loads, source):
                    if (anchor, depth) != (0, 2) or i not in jobs or jobs[i] != tuple(row) or i in records:
                        raise ValueError(f"Invalid adjacent-mate record {i} in {book}")
                    records[i] = proof
    else:
        historical_closure = runpy.run_path(str(SAIL / "common-cycle-closure.py"))
        catalog = historical_closure["catalog"]
        catalog.__globals__["HERE"] = HERE
        key, edges, rows = catalog()
        if len(rows) != 23:
            raise ValueError("Full cyclic orbit catalog has changed")
        book = HERE / f"common-cycle-closure-{residue}.jsonl.gz"
        jobs = {i: row for i, row in enumerate(rows) if i % modulus == residue}
        records = read_book(book, jobs)

    if options.replay and records.keys() != jobs.keys():
        raise ValueError(f"Incomplete {options.phase} book {book}")
    checks = historical_cubes["one"]["checks"]
    impossible = historical_cubes["one"]["lib"]["lib"]["Impossible"]
    for i, row in jobs.items():
        if i in records and not options.replay:
            continue
        try:
            formula = historical_cubes["formula"](key, edges, row)
        except impossible as exc:
            proof = "propagation: " + str(exc)
            if options.replay and proof != records[i]:
                raise ValueError(f"Mismatched propagation record {i}")
        else:
            if options.replay:
                proof = records[i]
            else:
                proof, status = trial(formula, checks["Solver"], options.seconds, options.budget)
                if proof is None:
                    print(i, status, flush=True)
                    continue
            checks["check"](formula, proof)
        if not options.replay:
            append(book, i, row, proof, options.phase)
            records[i] = proof
        print(i, proof if isinstance(proof, str) else len(proof), flush=True)

    additions = sum(len(proof) for proof in records.values() if isinstance(proof, list))
    print(options.phase, residue, "checked", len(records), "of", len(jobs), "proofs with",
          additions, "RUP additions", flush=True)
    if records.keys() != jobs.keys():
        raise SystemExit(1)


if __name__ == "__main__":
    main()
