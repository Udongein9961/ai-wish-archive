"""Generate or inventory the missing order-33 six-clique four-root proof records."""

import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import runpy
import subprocess
import sys


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[2] / "sail"


def references(tables):
    jobs = defaultdict(set)
    for tab in tables.values():
        for name, i, ordered, anchor in tab["four"]["references"]:
            jobs[name, ordered, anchor].add(i)
    return jobs


def read(path):
    with gzip.open(path, "rt", encoding="ascii") as source:
        yield from map(json.loads, source)


def verify(tables, selection, policy, residue, modulus, replay):
    four = references(tables)
    required_four = {(name.split("-")[3].split(".")[0], i, ordered, anchor)
                     for (name, ordered, anchor), indices in four.items() for i in indices}
    four_position = {key: i for i, key in enumerate(sorted(required_four))}
    five_keys = [(s, i) for s, table in sorted(tables.items()) for i in range(len(table["groups"]))]
    five_position = {key: i for i, key in enumerate(five_keys, len(required_four))}
    four_records = set()
    counts = Counter()
    grouping = policy["gp"]
    check = grouping["base"]["proof"]["check"]
    for (name, ordered, anchor), indices in sorted(four.items()):
        canonical_book = HERE / name
        books = ([canonical_book] if canonical_book.exists() else []) + sorted(
            HERE.glob(f"{name.removesuffix('.jsonl.gz')}-extra-*.jsonl.gz")
        )
        if not books:
            continue
        shape = name.split("-")[3].split(".")[0]
        signatures = json.loads((SAIL / f"six-eight-four-{shape}.json").read_text())["masks"]
        ds = tuple(map(int, shape))
        for book in books:
            for i, proof in read(book):
                key = shape, i, ordered, anchor
                if i in indices and key not in four_records:
                    four_records.add(key)
                    if replay and four_position[key] % modulus == residue:
                        if proof is None:
                            if 15 not in signatures[i]:
                                raise ValueError(f"Wrong empty projection in {book} group {i}")
                        else:
                            check(policy["fp"]["formula"](signatures[i], ds, ordered, anchor), proof)
                        counts["four"] += 1
                        counts["RUP additions"] += len(proof or ())
    five_records = set()
    for s, table in tables.items():
        policy["check_partition"](table)
        books = sorted(HERE.glob(f"six-eight-{s}-reduced-*.jsonl.gz"))
        books.extend(sorted(HERE.glob(f"six-eight-{s}-population-*.jsonl.gz")))
        books.extend(sorted(HERE.glob(f"six-eight-{s}-point-group-*.jsonl.gz")))
        for book in books:
            use_population = "-population-" in book.name
            use_points = "-point-group-" in book.name
            if use_population and replay:
                from rebuild_low_degree_groups import formula as population_formula, remaining_populations
                populations = remaining_populations(s)
            for i, proof in read(book):
                if not 0 <= i < len(table["groups"]):
                    raise ValueError(f"Group index {i} is out of range in {book}")
                key = s, i
                if key in five_records:
                    continue
                five_records.add(key)
                if replay and five_position[key] % modulus == residue:
                    group = table["groups"][i]
                    if use_points:
                        from rebuild_point_group import replay as replay_points
                        replay_points(grouping, table, s, i, proof)
                        counts["RUP additions"] += sum(len(trace) for _, trace in proof)
                    else:
                        if use_population:
                            exact_red = "-unique-red-" in book.name
                            clauses = population_formula(grouping, group, table["states"], populations,
                                                         "-red-cover-" in book.name or exact_red, exact_red)
                        else:
                            ds, ms, choices = grouping["regen"](group, table["states"])
                            clauses = grouping["five"]["formula"](ms, ds, choices, "-anchor-" in book.name)
                        check(clauses, proof)
                        counts["RUP additions"] += len(proof)
                    counts["five"] += 1
        missing = [i for i in range(len(table["groups"])) if (s, i) not in five_records]
        print(s, "missing five-root groups", len(missing), "out of", len(table["groups"]))
        if not replay:
            (HERE / f"six-eight-{s}-pending.json").write_text(json.dumps(missing) + "\n", encoding="ascii")
    required_five = len(five_keys)
    print(selection, "four-root proofs", len(four_records), "of", len(required_four),
          "five-root proofs", len(five_records), "of", required_five, flush=True)
    if replay:
        print("replayed", residue, modulus, dict(counts), flush=True)
        if four_records != required_four or len(five_records) != required_five:
            raise SystemExit(1)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--generate", action="store_true")
    cli.add_argument("--include", nargs="+")
    cli.add_argument("--budget", type=int, default=20000)
    cli.add_argument("--seconds", type=float, default=50)
    cli.add_argument("--one", action="store_true")
    cli.add_argument("--inventory", action="store_true")
    cli.add_argument("--replay", action="store_true")
    cli.add_argument("--slice", type=int, nargs=2, default=(0, 1))
    a = cli.parse_args()
    policy = runpy.run_path(str(SAIL / "six-eight-spectrum.py"))
    if a.inventory or a.replay:
        residue, modulus = a.slice
        if not 0 <= residue < modulus:
            cli.error("invalid slice")
        verify(policy["tables"](policy["SINGLE" if a.one else "SHAPES"]),
               "single" if a.one else "multiple", policy, residue, modulus, a.replay)
        return
    tables = policy["tables"](policy["SINGLE"] + policy["SHAPES"])
    for (name, ordered, anchor), indices in sorted(references(tables).items()):
        shape = name.split("-")[3].split(".")[0]
        if a.include and shape not in a.include:
            continue
        print(name, len(indices), "proofs", flush=True)
        if not a.generate:
            continue
        cmd = [sys.executable, "-B", str(SAIL / "six-eight-four.py"),
               "--degrees", shape, "--catalog", str(SAIL / f"six-eight-four-{shape}.json"),
               "--book", str(HERE / name), "--anchor", str(anchor),
               "--budget", str(a.budget), "--seconds", str(a.seconds)]
        if ordered:
            cmd.append("--ordered")
        cmd.extend(["--ids", *map(str, sorted(indices))])
        subprocess.run(cmd, check=True)


if __name__ == "__main__":
    main()
