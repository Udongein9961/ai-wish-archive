"""Check full order-33 hosts with an anchored red leaf star and exact root rows."""

import argparse
from collections import defaultdict
import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

from check_rup import check
from pysat.solvers import Solver


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[1] / "sail"
HOST = run_path(str(SAIL / "core-extension-sat.py"))
LIB = HOST["lib"]
SUPPORT = run_path(str(SAIL / "root-link-support.py"))["support"]
LEAVES = set(range(1, 15))


def add_profit_caps(state, selected, assignments, edges, pool, clauses, thresholds):
    sums = []
    for x in range(33):
        positive, negative = [], []
        offset = 0
        for y in range(33):
            if x == y or state.g[0][x] >> y & 1:
                continue
            red = state.g[1][x] >> y & 1
            if y == 0:
                # The central point has red block degree seven.
                if red:
                    offset -= 1
                else:
                    negative.append(edges[x][y])
                continue
            for d, dst in ((7, negative), (9, positive)):
                degree_flag = assignments.get((y, d))
                if degree_flag is None:
                    continue
                if red:
                    dst.append(degree_flag)
                else:
                    flag, edge = pool.id(), edges[x][y]
                    clauses.extend(([-flag, edge], [-flag, degree_flag], [flag, -edge, -degree_flag]))
                    dst.append(flag)
        sums.append((offset - len(negative), thresholds(positive + [-v for v in negative])))
    for select, profile in selected:
        if any(n for d, n in enumerate(profile) if d not in (7, 8, 9)):
            raise ValueError("Refined cap constraints require red degrees seven through nine")
        third = (profile[9] - profile[7]) // 3
        for x, (offset, count) in enumerate(sums):
            for d in (7, 8, 9):
                guard = [-select]
                if x == 0:
                    if d != 7:
                        continue
                elif (x, d) not in assignments:
                    continue
                else:
                    guard.append(-assignments[x, d])
                limits = []
                if d <= 8:
                    limits.append(10 + (d == 8) - 8 - (d - 8)**2 + third)
                if d >= 8:
                    limits.append(10 + (d == 8) - 8 - (d - 8)**2 - (d - 8) + 2 * third)
                limit = min(limits) - offset
                if limit < len(count):
                    clauses.append(guard + ([-count[limit]] if limit >= 0 else []))


def formula(adj, allowed, rows, leaf, degree, packing, strong_refined):
    state = LIB["State"](33)
    for x in range(1, 15, 2):
        state.block((0, x, x + 1), 1)
    for x in range(15, 33):
        state.paint(0, x, 0)
    for x, y in combinations(range(14), 2):
        state.paint(x + 1, y + 1, adj[x] >> y & 1)
    if packing is not None:
        for triple in packing:
            state.block(tuple(x + 1 for x in triple), 0)

    def span(domain):
        options = [i for i in range(6, 11) if domain >> (i - 5) & 1]
        return (options[0], options[-1])

    bounds = [(7, 7), *(span(mask) for mask in allowed), *([(6, 10)] * 18)]
    bounds[leaf + 1] = (degree, degree)
    neighbors = [x for x in range(14) if x != (leaf ^ 1) and adj[leaf] >> x & 1]
    begin = 15 + len(neighbors)
    end = begin + 2 * (degree - 1 - len(neighbors))
    if not 15 <= begin <= end <= 33:
        raise LIB["Impossible"]("Not enough points for the labeled red star")
    for i, x in enumerate(neighbors, 15):
        state.block((leaf + 1, x + 1, i), 1)
    for i in range(begin, end, 2):
        state.block((leaf + 1, i, i + 1), 1)
    for i in range(end, 33):
        state.paint(leaf + 1, i, 0)
    if packing is not None:
        used = {x for t in packing if leaf in t for x in t}
        unmatched = [x for x in range(14) if x != leaf and x not in used and not adj[leaf] >> x & 1]
        start = end + len(unmatched)
        if start > 33 or (33 - start) % 2:
            raise LIB["Impossible"]("Not enough points for the labeled blue star")
        for i, x in enumerate(unmatched, end):
            state.block((leaf + 1, x + 1, i), 0)
        for i in range(start, 33, 2):
            state.block((leaf + 1, i, i + 1), 0)
    state.propagate(bounds)
    SUPPORT(state, bounds, LIB["Impossible"])

    by_profile = defaultdict(list)
    for pop, distribution, blocks in rows:
        if distribution[degree - 5]:
            by_profile[(0,) * 5 + tuple(pop)].append((tuple(distribution), blocks))
    if not by_profile:
        raise LIB["Impossible"]("No root row supports the marked degree")

    def choose(st, _bounds, _roots, selected, assignments, edges, pool, clauses, thresholds, triples):
        selected = list(selected)
        if strong_refined:
            add_profit_caps(st, selected, assignments, edges, pool, clauses, thresholds)
        tracked = {}
        for d in range(5, 11):
            variables = [flag for (x, k), flag in assignments.items() if x in LEAVES and d == k]
            tracked[d] = (thresholds(variables), thresholds([-v for v in variables]))
        internal = [v for v, (t, c) in triples.items() if c == 0 and LEAVES.issuperset(t)]
        fixed = sum(c == 0 and LEAVES.issuperset(t) for t, c in st.blocks.items())
        tracked[0] = (thresholds(internal), thresholds([-v for v in internal]))
        count_flags = {}
        row_flags = {}

        def count_flag(key, target):
            choice = (key, target)
            if choice not in count_flags:
                flag = count_flags[choice] = pool.id()
                positive, negative = tracked[key]
                if not 0 <= target <= len(positive):
                    clauses.append([-flag])
                else:
                    if target < len(positive):
                        clauses.append([-flag, -positive[target]])
                    if target:
                        clauses.append([-flag, -negative[len(positive) - target]])
            return count_flags[choice]

        for (x, d), flag in assignments.items():
            if x in LEAVES and not allowed[x - 1] >> (d - 5) & 1:
                clauses.append([-flag])
            if x == leaf + 1 and d != degree:
                clauses.append([-flag])
        for select, pop in selected:
            choices = []
            for row in by_profile[pop]:
                distribution, blocks = row
                if row not in row_flags:
                    flag = row_flags[row] = pool.id()
                    for d, n in enumerate(distribution, 5):
                        clauses.append([-flag, count_flag(d, n)])
                    clauses.append([-flag, count_flag(0, blocks - fixed)])
                choices.append(row_flags[row])
            clauses.append([-select, *choices])

    seed = [row[:] for row in state.g]
    block_counts = {row[2] for row in rows}
    geometry = dict(clique_cuts=True, maximal_links=4, tight_four=True, seven_cap=True) if strong_refined else {}
    cnf, _, _ = HOST["solve"](
        state, bounds, "glucose4", 0, compile_only=True, maximum_codegree=8,
        neighborhoods=True, center_sides=(7, 9, seed, (False, False)),
        first_internal_bounds=(min(block_counts), max(block_counts)),
        profiles=sorted(by_profile), profile_roots=1, profile_choice_callback=choose, **geometry,
    )
    return cnf


def run(indices, profit, budget, replay, fixed_packs, shard, stride, refined, strong_refined, cover, outside_target):
    population = "from-target" if outside_target else "from-refined" if refined else "from140"
    data = json.loads((HERE / f"33-seven-profit10-{population}.json").read_text())
    for i in indices:
        _, word, adj, allowed, ids = data["graphs"][i]
        rows = [data["rows"][j] for j in ids if data["rows"][j][2] - word.bit_count() >= profit]
        if not rows:
            print(i, "no supporting rows", flush=True)
            continue
        leaf = min(range(14), key=lambda x: (allowed[x].bit_count(), -adj[x].bit_count(), x))
        if fixed_packs:
            cover = run_path(str(SAIL / "exterior-fixed-pack-orbits.py"))["orbit_cover"]
            cases = [(f"-h{h}-p{k}", pack, [row for row in rows if row[2] == h])
                     for h in sorted({row[2] for row in rows})
                     for k, (pack, _) in enumerate(cover(adj, allowed, h))]
        else:
            cases = [("", None, rows)]
        degrees = [degree for degree in range(6, 11) if allowed[leaf] >> (degree - 5) & 1]
        branches = [(tag, pack, relevant, degree) for tag, pack, relevant in cases for degree in degrees]
        missing = []
        checked = 0
        for tag, pack, relevant, degree in branches[shard::stride]:
            tag = "-target" + tag if outside_target else "-refined" + tag if refined else tag
            path = HERE / f"33-seven-anchored-profit{profit}-g{i}{tag}-d{degree}.json.gz"
            if cover:
                strong = path.with_name(path.name.replace(".json.gz", "-strong.json.gz"))
                use_strong = not path.exists() and strong.exists()
                if use_strong:
                    path = strong
                if not path.exists():
                    missing.append((tag, degree))
                    continue
                if replay:
                    verify(path, i, leaf, degree, adj, allowed, relevant, pack, budget, True, use_strong)
                checked += 1
                continue
            if strong_refined:
                if path.exists() and not replay:
                    continue
                path = path.with_name(path.name.replace(".json.gz", "-strong.json.gz"))
                if replay and not path.exists():
                    continue
            verify(path, i, leaf, degree, adj, allowed, relevant, pack, budget, replay, strong_refined)
        if cover:
            print(i, "covered", checked, "missing", missing, flush=True)
            if replay and missing:
                raise ValueError((i, "Incomplete degree and packing cover"))


def verify(path, index, leaf, degree, adj, allowed, rows, pack, budget, replay, strong_refined):
    print("case", index, "leaf", leaf, "degree", degree, "archive", path.name, flush=True)
    if replay or path.exists():
        with gzip.open(path, "rt", encoding="ascii") as source:
            expected = json.load(source)
    else:
        expected = None
    try:
        cnf = formula(adj, allowed, rows, leaf, degree, pack, strong_refined)
    except LIB["Impossible"] as exc:
        result = {"propagation": str(exc)}
    else:
        if expected is not None:
            result = expected
        else:
            with Solver(name="glucose4", bootstrap_with=cnf, with_proof=True) as solver:
                solver.conf_budget(budget)
                decision = solver.solve_limited()
                if decision is not False:
                    print(index, degree, "unresolved", decision, flush=True)
                    return
                trace = [line for line in solver.get_proof() if not line.startswith("d ")]
            if not trace or trace[-1] != "0":
                trace.append("0")
            result = {"rup": trace}
        check(cnf, result["rup"])
    if expected is None:
        with gzip.open(path, "xt", encoding="ascii") as out:
            json.dump(result, out, separators=(",", ":"))
    elif result != expected:
        raise ValueError("Certificate does not match the anchored graph")
    print(index, degree, len(result.get("rup", ())), "checked", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--indices", type=int, nargs="+", required=True)
    parser.add_argument("--profit", type=int, choices=(10, 11, 12), default=11)
    parser.add_argument("--budget", type=int, default=4000)
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--fixed-packs", action="store_true")
    parser.add_argument("--refined", action="store_true")
    parser.add_argument("--strong-refined", action="store_true")
    parser.add_argument("--cover", action="store_true", help="Check the union of both certificate variants")
    parser.add_argument("--outside-target", action="store_true")
    parser.add_argument("--slice", nargs=2, type=int, default=(0, 1))
    args = parser.parse_args()
    shard, stride = args.slice
    if not 0 <= shard < stride:
        parser.error("require 0 <= shard < stride")
    if args.strong_refined and not args.refined:
        parser.error("--strong-refined requires --refined")
    if args.outside_target and not args.refined:
        parser.error("--outside-target requires --refined")
    if args.cover and args.strong_refined:
        parser.error("--cover already includes the stronger certificates")
    run(args.indices, args.profit, args.budget, args.replay, args.fixed_packs,
        shard, stride, args.refined, args.strong_refined, args.cover, args.outside_target)
