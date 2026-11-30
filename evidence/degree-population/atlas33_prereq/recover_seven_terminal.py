"""Fill and independently replay the remaining all-seven six-clique groups."""

import argparse
import gzip
import json
from pathlib import Path
import runpy
import subprocess
import sys


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[2] / "sail"


def load(path):
    if not path.exists():
        return {}
    rows = {}
    with gzip.open(path, "rt", encoding="ascii") as source:
        for key, proof in map(json.loads, source):
            if key in rows:
                raise ValueError(f"Repeated proof at {path}, group {key}")
            rows[key] = proof
    return rows


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("shard", type=int, choices=range(4))
    cli.add_argument("--budget", type=int, default=21000)
    cli.add_argument("--replay", action="store_true")
    a = cli.parse_args()
    catalogue = HERE / "six-seven-exact-groups.json"
    table = json.loads(catalogue.read_text(encoding="ascii"))
    expected = set(range(a.shard, len(table["groups"]), 4))
    broad = load(HERE / f"six-seven-five-view-{a.shard}.jsonl.gz")
    early = load(HERE / f"six-seven-exact-anchor-{a.shard}.jsonl.gz")
    tail = HERE / f"six-seven-exact-final-{a.shard}.jsonl.gz"
    final = load(tail)
    if not (broad.keys() | early.keys() | final.keys()) <= expected:
        raise ValueError(f"Group outside shard {a.shard}")
    pending = sorted(expected - broad.keys() - early.keys() - final.keys())
    if pending and not a.replay:
        print(a.shard, "recovering", len(pending), "groups", flush=True)
        subprocess.run([sys.executable, "-B", str(SAIL / "six-eight-group-proof.py"), str(catalogue), str(tail),
                        "--ids", *map(str, pending), "--anchor", "--budget", str(a.budget)], check=True)
        final = load(tail)
        pending = sorted(expected - broad.keys() - early.keys() - final.keys())

    records = {i: (True, proof) for i, proof in {**early, **final}.items()}
    records.update({i: (False, proof) for i, proof in broad.items()})
    if a.replay:
        historical = runpy.run_path(str(SAIL / "six-seven-final.py"))
        data, six, groups = historical["inputs"]()
        historical["verify_assignments"](data, groups)
        grouping = runpy.run_path(str(SAIL / "six-eight-group-proof.py"))
        if [grouping["canonical"](data[i], (7,) * 6) for i in six] != list(map(tuple, table["states"])):
            raise ValueError("Unexpected exact projection catalogs")
        for i, ((masks, assigned), (degree, current_masks, indices)) in enumerate(zip(groups, table["groups"], strict=True)):
            if degree != "777777" or current_masks != masks or [six[j] for j in indices] != assigned:
                raise ValueError(f"Changed group assignment {i}")
        checker = historical["base"]["proof"]["check"]
        for i, (exact, proof) in records.items():
            if exact:
                ds, masks, choices = grouping["regen"](table["groups"][i], table["states"])
                clauses = grouping["five"]["formula"](masks, ds, choices, True)
            else:
                masks, _ = groups[i]
                clauses = historical["base"]["formula"]([1, 2, 4, 8, 16, 31] + masks,
                                                          width=5, sixth=True, extra_red=1, endpoint=True)
            checker(clauses, proof)
    states = sum(len(table["groups"][i][-1]) for i in records)
    print(a.shard, "groups", len(records), "of", len(expected), "covering", states, "states with",
          sum(len(proof) for _, proof in records.values()), "RUP additions", flush=True)
    if pending:
        print("pending", *pending, flush=True)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
