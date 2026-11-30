"""Discharge a projected six-clique group one full signature at a time."""

import argparse
import gzip
import json
from pathlib import Path
import runpy

from rebuild_low_degree_groups import remaining_populations
from rebuild_triangle_cycle import trial


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[2] / "sail"


def replay(grouping, table, pattern, group, proof_records, seconds=None):
    states = table["groups"][group][2]
    populations = remaining_populations(pattern)
    blue_degrees = [16 - d for d in range(6, 11) if any(row[d - 6] for row in populations)]
    base = grouping["base"]
    records = {} if proof_records is None else dict(proof_records)
    if proof_records is not None and records.keys() != set(states):
        raise ValueError("Incomplete full-signature group")
    for state in states:
        clauses = base["formula"](table["states"][state], width=6,
                                  blue_range=(min(blue_degrees), max(blue_degrees)),
                                  extra_red=2, endpoint=True, red_cover=True)
        if proof_records is None:
            proof, status = trial(clauses, base["Solver"], seconds, 150000, "glucose42")
            if proof is None:
                print(state, status, flush=True)
                continue
        else:
            proof = records[state]
        base["proof"]["check"](clauses, proof)
        records[state] = proof
        print(pattern, group, state, len(proof), flush=True)
    if records.keys() != set(states):
        raise RuntimeError("Full-signature group remains open")
    return [(i, records[i]) for i in states]


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("pattern")
    cli.add_argument("group", type=int)
    cli.add_argument("--seconds", type=float, default=70)
    args = cli.parse_args()
    if not args.pattern.isdecimal() or len(args.pattern) != 6:
        cli.error("invalid degree pattern")
    table = json.loads((SAIL / f"six-eight-{args.pattern}-reduced.json").read_text())
    grouping = runpy.run_path(str(SAIL / "six-eight-group-proof.py"))
    archive = HERE / f"six-eight-{args.pattern}-point-group-{args.group}.jsonl.gz"
    records = replay(grouping, table, args.pattern, args.group, None, args.seconds)
    with gzip.open(archive, "xt", encoding="ascii") as output:
        output.write(json.dumps([args.group, records], separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
