"""Regenerate the unrestricted order-33 codegree-nine graph cover."""

import argparse
from collections import Counter, defaultdict
import gzip
from itertools import combinations
import json
from pathlib import Path
import runpy
from threading import Timer

from pysat.solvers import Solver


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[1] / "sail"
SIZES = {(9, 9): 2336, (10, 9): 415, (10, 10): 12}
RETRY_IDS = {1582, 1838, 1990, 2062, 2273, 2278, 2302}


def catalog(first, second):
    near = runpy.run_path(str(SAIL / "near-clique-edge.py"))
    anchors = runpy.run_path(str(SAIL / "common-edge-anchors.py"))
    available = 42 - 2 * (first + second)
    graphs = [g for g in near["shapes"](8, True, available)
              if near["spect"]["matching_cover"](g, available)]
    expected = SIZES[first, second]
    if len(graphs) != expected:
        raise ValueError(("unexpected graph count", len(graphs), expected))
    groups = defaultdict(list)
    for i, graph in enumerate(graphs):
        skeleton, normalized = anchors["representative"](graph)
        if near["spect"]["canonical"](normalized) != graph:
            raise ValueError(("invalid normalized graph", i))
        groups[skeleton].append((i, normalized))
    return near, anchors["lift"], graphs, groups


def classify(near, lift, first, second, skeleton, subset, outcome):
    raw_pairs = list(combinations(range(8), 2))
    marks = [(a, b) for a, b in raw_pairs if skeleton[a] >> b & 1]
    try:
        state, degree = lift["prepare"](skeleton, first, second, False, marks)
    except lift["lib"]["lib"]["Impossible"] as error:
        for i, _ in subset:
            outcome[i] = f"preparation: {error}"
        return [], []
    formula, variables, _ = near["host"]["solve"](
        state, degree, "glucose4", 0, compile_only=True,
        maximum_codegree=9, codegree_roots=11, clique_cuts=True,
    )
    opened = []
    with Solver(name="minisat22", bootstrap_with=formula) as propagate:
        for i, graph in subset:
            assumptions = []
            for x, y in raw_pairs:
                color = graph[x] >> y & 1
                a, b = x + 3, y + 3
                if state.g[1 - color][a] >> b & 1:
                    outcome[i] = "forced color"
                    break
                if not state.g[color][a] >> b & 1:
                    assumptions.append((1 if color else -1) * variables[a][b])
            else:
                if propagate.propagate(assumptions=assumptions)[0]:
                    opened.append((i, assumptions))
                else:
                    outcome[i] = "unit contradiction"
    return formula, opened


def selector_formula(formula, top, batch):
    enhanced = formula.copy()
    selectors = []
    for k, (_, conditions) in enumerate(batch):
        selector = top + 1 + k
        selectors.append(selector)
        enhanced.extend([-selector, w] for w in conditions)
    enhanced.append(selectors)
    return enhanced


def proofs(first, second, shard, stride, seconds, conflicts, batch_size):
    near, lift, graphs, groups = catalog(first, second)
    expected = len(graphs)
    check = runpy.run_path(str(SAIL / "six-clique-proofbook.py"))["check"]
    stem = f"codegree9-33-{first}-{second}-{shard}"
    archive = HERE / f"{stem}.jsonl.gz"
    outcome = {}
    additions = 0
    with gzip.open(archive, "xt", encoding="ascii") as output:
        for position, (skeleton, entries) in enumerate(sorted(groups.items())):
            # Every process prepares the same small collection of formulas, then
            # disjoint residue classes of normalized graph indices are tested.
            subset = [entry for entry in entries if entry[0] % stride == shard]
            if not subset:
                continue
            formula, opened = classify(near, lift, first, second, skeleton, subset, outcome)
            if not opened:
                continue
            top = max(abs(v) for c in formula for v in c)
            for start in range(0, len(opened), batch_size):
                batch = opened[start:start + batch_size]
                enhanced = selector_formula(formula, top, batch)
                with Solver(name="glucose4", bootstrap_with=enhanced, with_proof=True) as solver:
                    solver.conf_budget(conflicts)
                    timer = Timer(seconds, solver.interrupt)
                    timer.start()
                    try:
                        result = solver.solve_limited(expect_interrupt=True)
                    finally:
                        timer.cancel()
                        timer.join()
                    if result is True:
                        raise ValueError(("unexpected complete SAT result", first, second, batch))
                    trace = [] if result is None else [r for r in solver.get_proof() if not r.startswith("d ")]
                ids = [i for i, _ in batch]
                if result is None:
                    for i in ids:
                        outcome[i] = "budget"
                    continue
                if not trace or trace[-1] != "0":
                    trace.append("0")
                check(enhanced, trace)
                for i in ids:
                    outcome[i] = "RUP"
                additions += len(trace)
                output.write(json.dumps([position, ids, trace], separators=(",", ":")) + "\n")
                output.flush()
            print(position, len(subset), dict(Counter(outcome[i] for i, _ in subset)), flush=True)
    if set(outcome) != set(range(shard, expected, stride)):
        raise ValueError("Incomplete coverage receipt")
    summary = dict(first=first, second=second, graphs=expected, groups=len(groups), additions=additions,
                   counts=dict(Counter(outcome.values())), cases=outcome)
    (HERE / f"{stem}.json").write_text(json.dumps(summary) + "\n", encoding="ascii")
    print(stem, len(outcome), summary["counts"], additions, flush=True)


def retry_formula(near, graph):
    state, degree = near["old"]["anchor"](33, graph, 9, 9, False)
    state.propagate(degree)
    near["support"](state, degree, near["lib"]["Impossible"])
    return near["host"]["solve"](
        state, degree, "glucose4", 0, compile_only=True, maximum_codegree=9, clique_cuts=True,
    )[0]


def retry(index, seconds, conflicts):
    near, _, graphs, _ = catalog(9, 9)
    check = runpy.run_path(str(SAIL / "six-clique-proofbook.py"))["check"]
    try:
        formula = retry_formula(near, graphs[index])
    except near["old"]["lib"]["Impossible"] as error:
        out = HERE / f"codegree9-33-retry-{index}-unit.json"
        out.write_text(json.dumps({"propagation": str(error)}) + "\n", encoding="ascii")
        print(index, "propagation", str(error), flush=True)
        return
    with Solver(name="glucose4", bootstrap_with=formula, with_proof=True) as solver:
        solver.conf_budget(conflicts)
        timer = Timer(seconds, solver.interrupt)
        timer.start()
        try:
            result = solver.solve_limited(expect_interrupt=True)
        finally:
            timer.cancel()
            timer.join()
        if result is not False:
            print(index, result, solver.accum_stats(), flush=True)
            return
        trace = [r for r in solver.get_proof() if not r.startswith("d ")]
    if not trace or trace[-1] != "0":
        trace.append("0")
    check(formula, trace)
    dest = HERE / f"codegree9-33-retry-{index}.json.gz"
    dest.write_bytes(gzip.compress(json.dumps(trace, separators=(",", ":")).encode("ascii"), mtime=0))
    print(index, "RUP", len(trace), flush=True)


def replay(first, second, shard, stride):
    from check_rup import check

    near, lift, graphs, groups = catalog(first, second)
    required = set(range(shard, len(graphs), stride))
    retries = required & RETRY_IDS if (first, second) == (9, 9) else set()
    archive = HERE / f"codegree9-33-{first}-{second}-{shard}.jsonl.gz"
    books = defaultdict(list)
    with gzip.open(archive, "rt", encoding="ascii") as source:
        for group, indices, trace in map(json.loads, source):
            if type(group) is not int or not indices or not isinstance(trace, list):
                raise ValueError("Invalid group proof record")
            books[group].append((indices, trace))
    result = {}
    grouped_additions = 0
    retry_additions = 0
    for position, (skeleton, entries) in enumerate(sorted(groups.items())):
        subset = [(i, graph) for i, graph in entries if i in required]
        if not subset:
            continue
        formula, opened = classify(near, lift, first, second, skeleton, subset, result)
        remaining = dict(opened)
        for indices, trace in books.pop(position, []):
            if (indices != sorted(set(indices)) or any(type(i) is not int for i in indices) or
                    not set(indices) <= remaining.keys() or set(indices) & retries):
                raise ValueError(("Misassigned or repeated grouped proof", first, second, position, indices))
            batch = [(i, remaining.pop(i)) for i in indices]
            top = max(abs(v) for c in formula for v in c)
            check(selector_formula(formula, top, batch), trace)
            result.update((i, "group RUP") for i in indices)
            grouped_additions += len(trace)
        if remaining.keys() != retries.intersection(i for i, _ in subset):
            raise ValueError(("Incomplete grouped disjunction cover", first, second, position, sorted(remaining)))
        for i in remaining:
            dest = HERE / f"codegree9-33-retry-{i}.json.gz"
            with gzip.open(dest, "rt", encoding="ascii") as source:
                trace = json.load(source)
            check(retry_formula(near, graphs[i]), trace)
            result[i] = "direct RUP"
            retry_additions += len(trace)
    if books or result.keys() != required:
        raise ValueError(("Incomplete endpoint coverage", first, second, shard))
    counts = Counter("propagation" if v not in ("group RUP", "direct RUP") else v for v in result.values())
    print(first, second, shard, len(result), dict(counts), grouped_additions, "group RUP additions",
          retry_additions, "direct RUP additions", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=int)
    p.add_argument("second", type=int)
    p.add_argument("shard", type=int)
    p.add_argument("stride", type=int)
    p.add_argument("--seconds", type=float, default=18)
    p.add_argument("--conflicts", type=int, default=30000)
    p.add_argument("--batch-size", type=int, default=12)
    modes = p.add_mutually_exclusive_group()
    modes.add_argument("--retry", type=int)
    modes.add_argument("--replay", action="store_true")
    a = p.parse_args()
    if (a.first, a.second) not in SIZES or not 0 <= a.shard < a.stride:
        p.error("unknown endpoint class or invalid shard")
    if a.replay:
        if a.stride != {(9, 9): 8, (10, 9): 2, (10, 10): 1}[a.first, a.second]:
            p.error("the replay requires the archived shard count for this endpoint class")
        replay(a.first, a.second, a.shard, a.stride)
    elif a.retry is None:
        proofs(a.first, a.second, a.shard, a.stride, a.seconds, a.conflicts, a.batch_size)
    else:
        retry(a.retry, a.seconds, a.conflicts)
