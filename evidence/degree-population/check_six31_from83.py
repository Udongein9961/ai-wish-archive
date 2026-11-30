"""Replay or search the order-31 six-clique blue-block projections."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

from check_rup import check
from pysat.formula import IDPool
from pysat.solvers import Solver


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[1] / "sail"
PROJECT = run_path(str(SAIL / "six-seven-blue-cnf.py"))["formula"]
SIX = run_path(str(SAIL / "six-balanced-stars.py"))


def outside_final_profiles():
    def load(name):
        rows = json.loads((HERE / f"{name}.json").read_text())["signedProfiles"]
        return {tuple(p.get(str(k), 0) for k in range(11)) for p in rows}

    broad = load("31-positive-deficit-published-counts")
    target = load("31-no-sample-with-triangles")
    exception = tuple(2 if d == 7 else 29 if d == 8 else 0 for d in range(11))
    if len(broad) != 83 or len(target) != 45 or not target <= broad or exception not in target:
        raise ValueError("Unexpected degree population inputs")
    outside = broad - (target - {exception})
    return sorted(outside | {tuple(p[15 - i] if 0 <= 15 - i < len(p) else 0 for i in range(11)) for p in outside})


def exact_hidden_rows(first, signature, members, full):
    rows = set()
    for i in members:
        degrees, masks = full[i]
        options = set()
        for hidden, degree in enumerate(degrees):
            if degree != first:
                continue
            visible = tuple(degrees[:hidden] + degrees[hidden + 1:])
            keep = (1 << hidden) - 1
            pairs = [((m & keep) | ((m >> 1) & ~keep), m >> hidden & 1) for m in masks]
            for transform in SIX["equal_degree_maps"](visible):
                transformed = sorted((transform[mask], -color) for mask, color in pairs)
                if [mask for mask, _ in transformed] == signature:
                    options.add(tuple(-color for _, color in transformed))
        if not options:
            raise ValueError((i, "No hidden row projects to the assigned five-root group"))
        rows.update(options)
    return sorted(rows)


def run(shard, stride, limits, budget, replay, maxima, five_root, outside_target, exact_hidden,
        exterior_codegree, unique_red, requested):
    source = "five-root-groups" if five_root else "signatures"
    data = json.loads((HERE / f"31-six-from83-{source}.json").read_text())
    if five_root:
        max_degrees = [max(hidden, *(5 + sum(m >> k & 1 for m in sig) // 2 for k in range(5)))
                       for hidden, sig, _ in data]
    else:
        max_degrees = [degrees[0] for degrees, _ in data]
    indices = [i for i, degree in enumerate(max_degrees) if degree in maxima]
    selected = indices[shard::stride]
    if requested:
        if len(set(requested)) != len(requested) or not set(requested) <= set(selected):
            raise ValueError("Requested index outside this shard or repeated")
        selected = requested
    if limits is not None:
        selected = selected[:limits]
    tag = "".join(map(str, sorted(set(maxima))))
    if five_root:
        tag = "five-root-" + tag
    profiles = None
    if outside_target:
        profiles = outside_final_profiles()
        tag += "-outside44"
    if exact_hidden:
        full = json.loads((HERE / "31-six-from83-signatures.json").read_text())
        tag += "-exact"
    if exterior_codegree:
        tag += "-all-pairs"
    if unique_red:
        tag += "-unique-red"
    path = HERE / f"31-six-from83-projected-{tag}-{shard}-of-{stride}.jsonl.gz"
    chosen = set(selected)
    records = {}
    if path.exists():
        with gzip.open(path, "rt", encoding="ascii") as src:
            for i, sig, proof in map(json.loads, src):
                if i in records or data[i][1] != sig:
                    raise ValueError("Unexpected signature in archive")
                records[i] = proof if replay and i in chosen else None
    if replay and not chosen <= records.keys():
        raise ValueError("Incomplete projected proof cover")
    undecided = []
    for i in selected:
        if i in records and not replay:
            continue
        first, sig = data[i][:2]
        options = dict(blue_range=(6, 9), extra_red=2 if five_root else 3, endpoint=True,
                       red_cover=True, maximum_codegree=7, populations=profiles,
                       exterior_codegree=exterior_codegree, unique_red=unique_red)
        if five_root:
            free = [*(1 << k for k in range(5)), 31, *sig]
            labels = {} if exact_hidden else None
            formula = PROJECT(free, width=5, sixth=True, hidden_degree=first, signature_cap=4,
                              labels=labels, **options)
            if exact_hidden and [] not in formula:
                edges = {key[1:]: flag for flag, key in labels.items() if key[0] == "edge"}
                pool = IDPool(start_from=1 + max(abs(v) for row in formula for v in row))
                selectors = []
                for row in exact_hidden_rows(first, sig, data[i][2], full):
                    flag = pool.id()
                    selectors.append(flag)
                    for k, red in enumerate(row, 16):
                        edge = edges[15, k]
                        formula.append([-flag, -edge if red else edge])
                formula.append(selectors)
        else:
            formula = PROJECT(sig, **options)
        if replay:
            proof = records[i]
        else:
            with Solver(name="glucose4", bootstrap_with=formula, with_proof=True) as solver:
                solver.conf_budget(budget)
                answer = solver.solve_limited()
                if answer is not False:
                    undecided.append([i, answer])
                    continue
                proof = [line for line in solver.get_proof() if not line.startswith("d ")]
            if not proof or proof[-1] != "0":
                proof.append("0")
        check(formula, proof)
        if not replay:
            with gzip.open(path, "at", encoding="ascii") as dst:
                dst.write(json.dumps([i, sig, proof], separators=(",", ":")) + "\n")
            records[i] = None
        print(i, "maximum", max_degrees[i], "RUP", len(proof), flush=True)
    print(len(set(selected) & records.keys()), "of", len(selected), "checked", flush=True)
    if undecided:
        print("unresolved", undecided, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--slice", nargs=2, type=int, default=(0, 1))
    parser.add_argument("--limit", type=int)
    parser.add_argument("--indices", type=int, nargs="+")
    parser.add_argument("--budget", type=int, default=4000)
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--five-root", action="store_true")
    parser.add_argument("--outside-target", action="store_true")
    parser.add_argument("--exact-hidden", action="store_true")
    parser.add_argument("--exterior-codegree", action="store_true")
    parser.add_argument("--unique-red", action="store_true")
    parser.add_argument("--maxima", nargs="+", type=int, default=[6, 7, 8, 9])
    args = parser.parse_args()
    shard, stride = args.slice
    if not 0 <= shard < stride:
        parser.error("require 0 <= shard < stride")
    if args.exact_hidden and not args.five_root:
        parser.error("--exact-hidden requires --five-root")
    run(shard, stride, args.limit, args.budget, args.replay, args.maxima,
        args.five_root, args.outside_target, args.exact_hidden, args.exterior_codegree,
        args.unique_red, args.indices)
