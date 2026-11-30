"""Use the unrestricted degree populations in hard six-clique projections."""

import argparse
from collections import Counter, defaultdict
import gzip
from itertools import combinations
import json
from pathlib import Path
import runpy

from pysat.card import CardEnc
from pysat.formula import IDPool

from rebuild_triangle_cycle import trial


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[2] / "sail"


def remaining_populations(pattern):
    roots = Counter(map(int, pattern))
    values = json.loads((SAIL / "neighbor-types-33.json").read_text())["signedProfiles"]
    rows = {tuple(p.get(str(16 - d if flip else d), 0) - roots[d] for d in range(6, 11))
            for p in values for flip in (0, 1)}
    return sorted(row for row in rows if min(row) >= 0)


def formula(grouping, group, states, populations, red_cover, unique_red=False):
    ds, ms, choices = grouping["regen"](group, states)
    base = grouping["base"]
    hidden = grouping["five"]["formula"]
    labels = {}
    namespace = hidden.__globals__
    original = namespace["base"]

    def retain_labels(*args, **kwargs):
        clauses = base["formula"](*args, **kwargs, red_cover=red_cover)
        labels.update(kwargs["labels"])
        return clauses

    namespace["base"] = {**original, "formula": retain_labels}
    try:
        cnf = hidden(ms, ds, choices, True)
    finally:
        namespace["base"] = original
    if not labels:
        return cnf

    pool = IDPool(start_from=1 + max(abs(v) for row in cnf for v in row))
    names = {name: index for index, name in labels.items()}
    if unique_red:
        red_choices = defaultdict(list)
        for index, (kind, *points) in labels.items():
            if kind == "redroot":
                red_choices[tuple(points[-2:])].append(index)
            elif kind == "red":
                for pair in combinations(points, 2):
                    red_choices[pair].append(index)
        for pair, choices in sorted(red_choices.items()):
            if len(choices) > 1 and 0 not in pair and 15 not in pair:
                cnf.extend(CardEnc.atmost(choices, bound=1, vpool=pool).clauses)
    masks = grouping["five"]["private5"] + [1, 2, 4, 8, 16, 31] + ms
    availability = {d for d in range(6, 11) if any(row[d - 6] for row in populations)}
    flags = {d: [] for d in sorted(availability)}

    def equal(lits, target, guard):
        return [[-guard, *row] for row in CardEnc.equals(lits, bound=target, vpool=pool).clauses]

    for x, m in enumerate(masks):
        if x == 15:  # The hidden sixth root has already been subtracted.
            continue
        edge_lits = [names["edge", *sorted((x, y))] for y in range(28) if y != x]
        vertex_flags = []
        for d in flags:
            marked = pool.id()
            flags[d].append(marked)
            vertex_flags.append(marked)
            cnf.extend(equal(edge_lits, 2 * (16 - d) - 5 + m.bit_count(), marked))
        cnf.append(vertex_flags)

    alternatives = []
    for row in populations:
        selected = pool.id()
        alternatives.append(selected)
        for d, lits in flags.items():
            cnf.extend(equal(lits, row[d - 6], selected))
    cnf.append(alternatives)
    return cnf


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("pattern")
    cli.add_argument("--slice", type=int, nargs=2, default=(0, 1))
    cli.add_argument("--ids", type=int, nargs="+")
    cli.add_argument("--budget", type=int, default=20000)
    cli.add_argument("--seconds", type=float, default=55)
    cli.add_argument("--red-cover", action="store_true")
    cli.add_argument("--unique-red", action="store_true")
    cli.add_argument("--solver", choices=("glucose4", "glucose42"), default="glucose4")
    cli.add_argument("--replay", action="store_true")
    args = cli.parse_args()
    residue, modulus = args.slice
    shape = args.pattern
    if not shape.isdecimal() or len(shape) != 6 or not 0 <= residue < modulus:
        cli.error("invalid degree pattern or worker slice")
    table = json.loads((SAIL / f"six-eight-{shape}-reduced.json").read_text())
    populations = remaining_populations(shape)
    if not populations:
        raise ValueError("This degree pattern already violates the population bounds")
    grouping = runpy.run_path(str(SAIL / "six-eight-group-proof.py"))
    check = grouping["base"]["proof"]["check"]
    method = "population"
    if args.unique_red:
        method += "-unique-red"
    elif args.red_cover:
        method += "-red-cover"
    archive = HERE / f"six-eight-{shape}-{method}-{residue}-of-{modulus}.jsonl.gz"
    records = {}
    if archive.exists():
        with gzip.open(archive, "rt", encoding="ascii") as inp:
            for i, trace in map(json.loads, inp):
                if not 0 <= i < len(table["groups"]) or i % modulus != residue or i in records:
                    raise ValueError(f"Invalid result record {i}")
                records[i] = trace
    ids = args.ids if args.ids is not None else range(len(table["groups"]))
    targets = set(i for i in ids if i % modulus == residue)
    if args.replay:
        targets = records.keys()
    print(shape, len(populations), "remaining degree populations", len(targets), "groups", flush=True)
    for i in sorted(targets):
        if i in records and not args.replay:
            continue
        clauses = formula(grouping, table["groups"][i], table["states"], populations,
                          args.red_cover or args.unique_red, args.unique_red)
        if args.replay:
            proof = records[i]
        else:
            proof, status = trial(clauses, grouping["base"]["Solver"], args.seconds, args.budget, args.solver)
            if proof is None:
                print(i, status, flush=True)
                continue
        check(clauses, proof)
        if not args.replay:
            with gzip.open(archive, "at", encoding="ascii") as output:
                output.write(json.dumps([i, proof], separators=(",", ":")) + "\n")
            records[i] = proof
        print(i, len(proof), flush=True)
    print("verified", len(targets & records.keys()), "of", len(targets), "groups with",
          sum(len(records[i]) for i in targets & records.keys()), "RUP additions", flush=True)
    if not targets <= records.keys():
        raise SystemExit(1)


if __name__ == "__main__":
    main()
