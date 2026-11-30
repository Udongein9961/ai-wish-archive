"""Archive exact order-33 population exclusions with explicit local bounds."""

import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import warnings

import numpy as np
from scipy.optimize import OptimizeWarning, linprog
from scipy.sparse import hstack


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[1] / "sail"
MODEL = runpy.run_path(str(SAIL / "neighbor-types.py"))
PACKING = MODEL["packing_test"]((), native_counts=((7, 16), (8, 23)),
                                native_profit=((7, 9), (8, 11)))
BLOCK_COUNTS = MODEL["packing_test"]((), native_counts=((7, 16), (8, 23)))
OPTIONS = {"threads": 1}


def problem(profile, packing=PACKING):
    mass = 176 + 33 * 32 - 2 * sum(n * (2 * k - 16)**2 for k, n in profile.items())

    def extended(*args):
        nonlocal mass
        model = MODEL["extend"](*args, maximum_w=8, gram=True, packed=packing)
        if model is not None:
            mass += model[-1]
        return model

    return MODEL["base"]["test"](profile, extended, inspect_model=lambda *args: args), mass


def check(model, mass, weights):
    equalities, upper, target, bound = model
    used = set()
    scores = [0] * equalities.shape[1]
    lhs = 0
    for side, row, weight in weights:
        if (type(side) is not int or side not in (0, 1) or type(row) is not int or
                type(weight) is not int or weight == 0 or side == 1 and weight > 0 or
                (side, row) in used):
            raise ValueError(("Invalid separator entry", side, row, weight))
        used.add((side, row))
        mat, rhs = (upper, bound) if side else (equalities, target)
        if not 0 <= row < len(rhs):
            raise ValueError(("Row outside the model", side, row))
        lhs += weight * int(rhs[row])
        values = mat.getrow(row)
        for col, val in zip(values.indices, values.data):
            scores[col] += weight * int(val)
    margin = lhs - mass * max(0, max(scores))
    if margin <= 0:
        raise ValueError(("Nonpositive separator margin", margin))
    return margin


def generate(model, mass):
    E, U, b, d = model
    lp = linprog(np.zeros(E.shape[1]), A_eq=E, b_eq=b, A_ub=U, b_ub=d,
                 method="highs", options=OPTIONS)
    if not lp.success and lp.status != 2:
        lp = linprog(np.zeros(E.shape[1]), A_eq=E, b_eq=b, A_ub=U, b_ub=d,
                     method="highs-ipm", options={**OPTIONS, "presolve": False})
    if lp.status != 2:
        return {"retained": True}
    rows = hstack((E.T, U.T), format="csr")
    dual = linprog(-np.r_[b, d], A_ub=rows, b_ub=np.zeros(E.shape[1]),
                   bounds=[(-1, 1)] * len(b) + [(-1, 0)] * len(d), method="highs", options=OPTIONS)
    if not dual.success:
        raise ValueError(("Dual search failed", dual.message))
    for exponent in (9, 12, 15):
        weights = [
            [side, i, w]
            for side, values in enumerate((dual.x[:len(b)], dual.x[len(b):]))
            for i, x in enumerate(values)
            if (w := round(10**exponent * float(x)))
        ]
        try:
            margin = check(model, mass, weights)
        except ValueError:
            continue
        return {"weights": weights, "margin": margin}
    raise ValueError("No exact separator")


def run(shard, stride, replay, block_counts_only, minimum_deficit, seven_profit=None, eight_profit=None):
    cases = list(enumerate(MODEL["base"]["profiles"](33)))
    family, packing = ("block-count-proof", BLOCK_COUNTS) if block_counts_only else ("no-deficit-proof", PACKING)
    if minimum_deficit is not None:
        name = {1: "one", 2: "two", 3: "three"}[minimum_deficit]
        family = f"deficit-{name}-delta"
        packing = MODEL["packing_test"]((), native_counts=((7, 16), (8, 23)),
                                        native_min_deficit=((8, minimum_deficit),))
    if seven_profit is not None:
        family = f"seven-profit-{seven_profit}"
        profits = ((7, seven_profit),)
        if eight_profit is None:
            family += "-only"
        else:
            family += f"-eight-profit-{eight_profit}"
            profits += ((8, eight_profit),)
        packing = MODEL["packing_test"]((), native_counts=((7, 16), (8, 23)),
                                        native_profit=profits)
    if minimum_deficit is not None or seven_profit is not None:
        source = json.loads((HERE / "33-published-local-caps.json").read_text())["signedProfiles"]
        keys = {tuple(sorted((int(k), v) for k, v in row.items())) for row in source}
        cases = [(i, row) for i, row in cases if tuple(sorted(row.items())) in keys]
        if len(cases) != len(keys) or len(cases) != 140:
            raise ValueError("Incorrect input for the population refinement")
    path = HERE / f"33-{family}-{shard}-of-{stride}.jsonl"
    counts = Counter()
    retained = set()
    cases = cases[shard::stride]
    if replay:
        with path.open(encoding="ascii") as inp:
            records = [json.loads(line) for line in inp]
        if [record[0] for record in records] != [i for i, _ in cases]:
            raise ValueError("Incorrect archive coverage")
    else:
        records = None
    with (path.open("x", encoding="ascii") if not replay else path.open(encoding="ascii")) as out:
        for pos, (i, profile) in enumerate(cases):
            model, mass = problem(profile, packing)
            if not replay:
                evidence = {"empty": True} if model is False else generate(model, mass)
                print(json.dumps([i, profile, evidence], separators=(",", ":")), file=out, flush=True)
            else:
                _, old_profile, evidence = records[pos]
                if {int(k): v for k, v in old_profile.items()} != profile:
                    raise ValueError(("Profile mismatch", i))
                if model is False:
                    if evidence != {"empty": True}:
                        raise ValueError(("Missing empty model receipt", i))
                elif evidence != {"retained": True}:
                    if set(evidence) != {"weights", "margin"}:
                        raise ValueError(("Invalid proof entry", i))
                    if check(model, mass, evidence["weights"]) != evidence["margin"]:
                        raise ValueError(("Incorrect archived margin", i))
            counts[next(iter(evidence))] += 1
            if evidence == {"retained": True}:
                retained.add(tuple(sorted(profile.items())))
    print(shard, len(cases), dict(counts), flush=True)
    return counts, retained


def replay_profit_cover():
    counts = Counter()
    retained = set()
    for shard in range(8):
        stats, rows = run(shard, 8, True, False, None)
        if retained & rows:
            raise ValueError("Repeated profile across shards")
        counts.update(stats)
        retained.update(rows)
    path = HERE / "33-profit9-population-candidates-replayed.json"
    raw = json.loads(path.read_text())
    rows = {tuple(sorted((int(k), n) for k, n in row.items())) for row in raw["signedProfiles"]}
    if counts != {"empty": 339, "weights": 753, "retained": 28} or rows != retained:
        raise ValueError("Unexpected survivors after the profit-bound screen")
    if not {((8, 33),), ((8, 18), (9, 15))} <= retained:
        raise ValueError("Expected terminal profiles are absent")
    print("order 33", dict(counts), flush=True)


if __name__ == "__main__":
    warnings.filterwarnings("ignore", message="Unrecognized options detected", category=OptimizeWarning)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shard", type=int)
    parser.add_argument("stride", type=int)
    parser.add_argument("--replay", action="store_true")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--block-counts-only", action="store_true")
    modes.add_argument("--deficit-three", dest="minimum_deficit", action="store_const", const=3)
    modes.add_argument("--eight-minimum-deficit", dest="minimum_deficit", type=int, choices=range(1, 4))
    modes.add_argument("--seven-profit", "--seven-profit-only", type=int, choices=(9, 10))
    parser.add_argument("--eight-profit", type=int, choices=(11,))
    parser.add_argument("--profit-cover", action="store_true", help="Replay the full 28-profile screen")
    args = parser.parse_args()
    if not 0 <= args.shard < args.stride:
        parser.error("shard must be a valid residue modulo stride")
    if args.eight_profit is not None and args.seven_profit is None:
        parser.error("--eight-profit requires --seven-profit")
    if args.profit_cover:
        if ((args.shard, args.stride) != (0, 8) or args.block_counts_only or
                args.minimum_deficit is not None or args.seven_profit is not None):
            parser.error("run the complete archived profit screen with 0 8 --profit-cover")
        replay_profit_cover()
    else:
        run(args.shard, args.stride, args.replay, args.block_counts_only, args.minimum_deficit,
            args.seven_profit, args.eight_profit)
