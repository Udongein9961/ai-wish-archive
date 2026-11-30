"""Reconstruct maximum-codegree CNFs and replay RUP with periodic clause deletion."""

import argparse
from collections import Counter
import gzip
from hashlib import file_digest
import json
from pathlib import Path
import runpy

from pysat.solvers import Solver


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[1] / "sail"
CHECKPOINT_EVERY = 50000
CATALOGS = {
    (8, 8, 8): (571, 3), (8, 8, 9): (266, 3), (8, 8, 10): (66, 1),
    (8, 9, 9): (66, 1), (8, 9, 10): (1, 1), (8, 10, 10): (0, 1),
    (9, 9, 9): (415, 3), (9, 10, 9): (12, 1),
}
ORDER33_CATALOGS = {(10, 10, 10): (185, 2)}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def replay(cnf, trace, variables, interval, checkpoint=None, identity=None, retain_short=0, initial_checkpoint=None):
    """Dropping any previously verified clause preserves soundness."""
    active = Counter()
    additions = 0
    dropped = 0
    retained = set()
    rebuilding = True
    previous_line = 0
    resume = checkpoint if checkpoint is not None and checkpoint.is_file() else initial_checkpoint
    if resume is not None and resume.is_file():
        saved = json.loads(resume.read_text())
        require(saved.get("identity") == identity, ("checkpoint identity changed", resume))
        previous_line = saved.get("lines")
        require(type(previous_line) is int and previous_line > 0 and
                type(saved.get("additions")) is int and 0 < saved["additions"] <= previous_line and
                type(saved.get("rebuilding")) is bool, ("invalid checkpoint", checkpoint))
        rebuilding = saved["rebuilding"] or retain_short > 0
        print(trace.parent.name, "restoring locally checked prefix", saved["additions"], flush=True)
    checker = Solver(name="minisat22", bootstrap_with=cnf)
    try:
        with gzip.open(trace, "rt", encoding="ascii") as stream:
            for line_number, line in enumerate(stream, 1):
                deletion = line.startswith("d ")
                row = [int(v) for v in (line[2:] if deletion else line).split()]
                require(row and row[-1] == 0 and all(0 < abs(v) <= variables for v in row[:-1]),
                        ("invalid DRAT row", additions))
                clause = row[:-1]
                key = tuple(sorted(clause))
                if deletion:
                    require(line_number != previous_line, ("checkpoint ends at deletion", checkpoint))
                    if len(clause) <= retain_short and key in active:
                        retained.add(key)
                    if key in active:
                        active[key] -= 1
                        if active[key] == 0:
                            del active[key]
                            dropped += 1
                    continue
                if line_number <= previous_line:
                    require(clause, ("checkpoint crosses empty clause", checkpoint))
                else:
                    assumptions = [-v for v in clause]
                    survived = checker.propagate(assumptions=assumptions)[0]
                    if survived and rebuilding:
                        # All additions before this line have been checked.
                        # Restoring dropped clauses only strengthens the RUP test.
                        checker.delete()
                        checker = Solver(name="minisat22", bootstrap_with=cnf)
                        with gzip.open(trace, "rt", encoding="ascii") as prefix:
                            preceding = (row for row in prefix if not row.startswith("d "))
                            checker.append_formula([int(x) for x in next(preceding).split()[:-1]]
                                                   for _ in range(additions))
                        active.clear()
                        rebuilding = False
                        survived = checker.propagate(assumptions=assumptions)[0]
                    require(not survived, ("failed RUP", trace, additions))
                additions += 1
                if line_number == previous_line:
                    require(additions == saved["additions"], ("checkpoint count mismatch", checkpoint))
                if line_number <= previous_line and rebuilding:
                    active[key] += 1
                    if line_number == previous_line:
                        checker.append_formula(active.keys() | retained if retain_short else active)
                        dropped = 0
                    continue
                if not clause:
                    return additions
                checker.add_clause(clause)
                if rebuilding:
                    active[key] += 1
                if rebuilding and dropped >= interval:
                    checker.delete()
                    checker = Solver(name="minisat22", bootstrap_with=cnf)
                    checker.append_formula(active.keys() | retained if retain_short else active)
                    dropped = 0
                if line_number > previous_line and additions % CHECKPOINT_EVERY == 0:
                    print(trace.parent.name, additions, "additions", len(active), "active", flush=True)
                    if checkpoint is not None:
                        record = dict(identity=identity, lines=line_number,
                                      additions=additions, rebuilding=rebuilding)
                        temporary = checkpoint.with_suffix(".tmp")
                        temporary.write_text(json.dumps(record) + "\n", encoding="ascii")
                        temporary.replace(checkpoint)
        raise ValueError(("missing empty clause", trace))
    finally:
        checker.delete()


def audit(shard, indices, interval, tag, max_bytes, checkpoint, retain_short=0,
          endpoints=(8, 8, 8), compile_only=False, trace_root=HERE, proof_only=False, fresh=False, order=31):
    k, a, b = endpoints
    size, stride = (CATALOGS if order == 31 else ORDER33_CATALOGS)[endpoints]
    observers = order + k - 2 * (a + b)
    near = runpy.run_path(str(SAIL / "near-clique-edge.py"))
    raw = near["shapes"](k - 1, True, observers) if observers >= 0 else []
    graphs = [g for g in raw if near["spect"]["matching_cover"](g, observers)]
    source = trace_root / f"max-{order}-{k}-{a}-{b}-{shard}"
    old = json.loads(source.with_suffix(".json").read_text())
    require(len(graphs) == size and [list(g) for g in graphs] == old["graphs"],
            ("graph catalog changed", order, endpoints))
    require(set(map(int, old["results"])) == set(range(shard, size, stride)),
            ("graph catalog incomplete", order, endpoints, shard))
    choices = sorted(map(int, old["results"])) if not indices else indices
    suffix = f"-g{indices[0]}" if tag == "case" else f"-{tag}" if tag else ""
    if retain_short:
        suffix += f"-retain{retain_short}"
    order_suffix = "" if order == 31 else f"-{order}"
    receipt = HERE / f"w{k}-rebuild{order_suffix}-{a}-{b}-{shard}{suffix}.json"
    use_receipt = not (compile_only or fresh)
    results = json.loads(receipt.read_text()) if use_receipt and receipt.exists() else {}
    for index in choices:
        if str(index) in results:
            continue
        expected = old["results"][str(index)]
        path = source / f"g{index}"
        if max_bytes is not None and expected[0] == "UNSAT" and (path / "proof.drat.gz").stat().st_size > max_bytes:
            continue
        try:
            state, degree = near["old"]["anchor"](order, graphs[index], a, b, False)
            state.propagate(degree)
            near["support"](state, degree, near["lib"]["Impossible"])
        except near["lib"]["Impossible"] as error:
            require([str(error), 0] == expected, ("unexpected propagation", index, str(error)))
            results[str(index)] = str(error)
        else:
            formula, _, _ = near["host"]["solve"](
                state, degree, "glucose4", 0, compile_only=True, clique_cuts=True, maximum_codegree=k,
            )
            require(expected[0] == "UNSAT", ("proof expected", index))
            variables = max((abs(v) for clause in formula for v in clause), default=0)
            if not proof_only:
                with gzip.open(path / "formula.cnf.gz", "rt", encoding="ascii") as stream:
                    header = next(stream).split()
                    require(header[:2] == ["p", "cnf"], ("invalid CNF header", index))
                    maximum, count = map(int, header[2:])
                    require(count == len(formula) and maximum >= variables, ("CNF size mismatch", index))
                    for number, clause in enumerate(formula):
                        require([int(v) for v in next(stream).split()] == [*clause, 0],
                                ("CNF mismatch", endpoints, index, number))
                    require(not stream.read(1), ("extra CNF data", index))
                    variables = maximum
            if compile_only:
                results[str(index)] = "formula matched"
                continue
            trace = path / "proof.drat.gz"
            if checkpoint:
                hashes = []
                for artifact in (path / "formula.cnf.gz", trace):
                    with artifact.open("rb") as binary:
                        hashes.append(file_digest(binary, "sha256").hexdigest())
                original = HERE / f"w8-progress-{shard}-{index}.json"
                progress = original if not retain_short else original.with_stem(f"{original.stem}-retain{retain_short}")
                results[str(index)] = replay(formula, trace, variables, interval, progress,
                                             [1, shard, index, interval, *hashes], retain_short, original)
            else:
                results[str(index)] = replay(formula, trace, variables, interval, retain_short=retain_short)
            print(index, results[str(index)], "checked additions", flush=True)
        if use_receipt:
            temporary = receipt.with_suffix(".tmp")
            temporary.write_text(json.dumps(results, sort_keys=True) + "\n", encoding="ascii")
            temporary.replace(receipt)
    additions = sum(n for n in results.values() if isinstance(n, int))
    print(endpoints, shard, len(results), "formula checks" if compile_only else "checked cases",
          additions, "checked RUP additions", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shard", type=int, choices=range(3))
    parser.add_argument("indices", type=int, nargs="*")
    parser.add_argument("--interval", type=int, default=12000)
    parser.add_argument("--tag", choices=("heavy", "medium", "case"))
    parser.add_argument("--max-bytes", type=int)
    parser.add_argument("--local-checkpoint", action="store_true",
                        help="Trust only locally written prefix receipts for resuming interrupted runs")
    parser.add_argument("--retain-short", type=int, default=0,
                        help="Keep deleted verified clauses at or below this length when rebuilding")
    parser.add_argument("--endpoints", type=int, nargs=3, default=(8, 8, 8), metavar=("W", "A", "B"))
    parser.add_argument("--order", type=int, choices=(31, 33), default=31)
    parser.add_argument("--compile-only", action="store_true")
    parser.add_argument("--trace-root", type=Path, default=HERE)
    parser.add_argument("--proof-only", action="store_true", help="Replay traces on freshly generated CNFs")
    parser.add_argument("--fresh", action="store_true", help="Replay all selected cases without local receipts")
    args = parser.parse_args()
    if args.interval < 1:
        parser.error("--interval must be positive")
    if args.retain_short < 0:
        parser.error("--retain-short must be nonnegative")
    if args.tag == "case" and len(args.indices) != 1:
        parser.error("--tag case requires exactly one graph index")
    endpoints = tuple(args.endpoints)
    catalogs = CATALOGS if args.order == 31 else ORDER33_CATALOGS
    if endpoints not in catalogs or args.shard >= catalogs[endpoints][1]:
        parser.error("unknown endpoint class or shard")
    if args.local_checkpoint and (args.order != 31 or endpoints != (8, 8, 8) or
                                  args.compile_only or args.proof_only or args.fresh):
        parser.error("local checkpoints are available only for proof replay at (8, 8, 8)")
    if args.proof_only and args.compile_only:
        parser.error("choose proof replay or comparison with archived formulas")
    audit(args.shard, args.indices, args.interval, args.tag, args.max_bytes,
          args.local_checkpoint, args.retain_short, endpoints, args.compile_only,
          args.trace_root, args.proof_only, args.fresh, args.order)
