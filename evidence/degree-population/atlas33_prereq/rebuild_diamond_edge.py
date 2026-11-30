"""Refute high-degree universal pairs in fourteen-edge six-sets."""

import argparse
import gzip
from itertools import combinations
import json
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[2] / "sail"
CASES = ((9, 9, 8), (10, 6, 5), (10, 6, 6), (10, 7, 6), (10, 7, 7), (10, 8, 8))


def catalog(kit, a, b, w):
    capacity = 33 + w - 2 * (a + b)
    patterns = kit["shapes"](w - 1, False, capacity)
    return [g for g in patterns if any(sum(g[u] >> v & 1 for u, v in combinations(four, 2)) == 5
                                       for four in combinations(range(w - 1), 4))
            and kit["spect"]["matching_cover"](g, capacity)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=int, choices=range(len(CASES)))
    parser.add_argument("--slice", type=int, nargs=2, default=(0, 1))
    parser.add_argument("--budget", type=int, default=20000)
    parser.add_argument("--seconds", type=float, default=65)
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--defer-graphs", type=int, nargs="+", default=(),
                        help="exclude the named graph indices from this replay scope")
    parser.add_argument("--with-profiles", action="store_true")
    args = parser.parse_args()
    residue, modulus = args.slice
    if not 0 <= residue < modulus:
        parser.error("invalid slice")
    from rebuild_triangle_cycle import trial

    kit = runpy.run_path(str(SAIL / "near-clique-edge.py"))
    checker = runpy.run_path(str(SAIL / "six-clique-proofbook.py"))
    a, b, w = CASES[args.case]
    rows = catalog(kit, a, b, w)
    all_targets = set(range(residue, len(rows), modulus))
    targets = all_targets.copy()
    deferred = set(args.defer_graphs)
    if deferred:
        if not args.replay or args.with_profiles or len(deferred) != len(args.defer_graphs):
            parser.error("--defer-graphs requires ordinary replay and distinct graph indices")
        if not deferred <= set(range(len(rows))):
            parser.error("a deferred graph is outside the regenerated catalogue")
        targets.difference_update(deferred)
    print((a, b, w), len(rows), "graphs in the cover", flush=True)
    name = HERE / f"diamond-edge-{a}-{b}-{w}-{residue}-of-{modulus}.jsonl.gz"
    selections = None
    if args.with_profiles:
        base = set()
        if name.exists():
            with gzip.open(name, "rt", encoding="ascii") as source:
                base.update(row[0] for row in map(json.loads, source))
        targets -= base
        name = name.with_name(name.name.replace(".jsonl.gz", "-profiles.jsonl.gz"))
        raw = json.loads((HERE.parent / "33-published-local-caps.json").read_text())["signedProfiles"]
        pops = {tuple(p.get(str(16 - i if flip else i), 0) for i in range(11))
                for p in raw for flip in (False, True)}
        selections = sorted(p for p in pops if (p[a] >= 2 if a == b else p[a] > 0 and p[b] > 0))
    records = {}
    if name.exists():
        with gzip.open(name, "rt", encoding="ascii") as source:
            for i, graph, proof in map(json.loads, source):
                if i not in all_targets or i in records or tuple(graph) != rows[i]:
                    raise ValueError(f"Invalid proof record {i}")
                records[i] = proof
    if args.replay and not targets <= records.keys():
        raise ValueError(f"Proofbook {name} does not cover slice")
    for i in sorted(targets):
        if i in records and not args.replay:
            continue
        g = rows[i]
        try:
            if selections == []:
                raise kit["lib"]["Impossible"]("No verified population has both endpoint degrees")
            state, bounds = kit["old"]["anchor"](33, g, a, b, selections is None)
            if selections is not None:
                remaining = [d for d in range(11) if any(p[d] > (d == a) + (d == b) for p in selections)]
                bounds[2:] = [(min(remaining), max(remaining))] * 31
                state.propagate(bounds)
            kit["support"](state, bounds, kit["lib"]["Impossible"])
        except kit["lib"]["Impossible"] as exc:
            proof = "propagation: " + str(exc)
            if args.replay and records[i] != proof:
                raise ValueError(f"Propagation mismatch in graph {i}")
        else:
            clauses = kit["host"]["solve"](state, bounds, "glucose4", 0, compile_only=True,
                                            clique_cuts=True, maximal_links=4, tight_four=True,
                                            maximum_codegree=8, codegree_roots=0, seven_cap=True,
                                            profiles=selections, profile_roots=2)[0]
            if args.replay:
                proof = records[i]
            else:
                proof, status = trial(clauses, checker["Solver"], args.seconds, args.budget)
                if proof is None:
                    print(i, status, flush=True)
                    continue
            checker["check"](clauses, proof)
        if not args.replay:
            with gzip.open(name, "at", encoding="ascii") as finished:
                finished.write(json.dumps([i, g, proof], separators=(",", ":")) + "\n")
            records[i] = proof
        print(i, proof if isinstance(proof, str) else len(proof), flush=True)
    checked = [records[i] for i in sorted(targets & records.keys())]
    print("checked", len(checked), "of", len(targets), "graphs with",
          sum(len(proof) for proof in checked if isinstance(proof, list)), "RUP additions", flush=True)
    if not targets <= records.keys():
        raise SystemExit(1)


if __name__ == "__main__":
    main()
