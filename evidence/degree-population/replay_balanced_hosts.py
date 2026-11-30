"""Rebuild the terminal balanced fourteen-edge formulas and replay the traces."""

import argparse
import gzip
import json
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[1] / "sail"


def replay(shard, stride, cases=None):
    core = runpy.run_path(str(SAIL / "balanced-dense-stars.py"))
    support = runpy.run_path(str(SAIL / "root-link-support.py"))["support"]
    check = runpy.run_path(str(SAIL / "six-clique-proofbook.py"))["check"]
    signatures, counts = core["signatures"](4)
    if counts != [1, 4, 19, 155]:
        raise ValueError("Unexpected cardinalities")
    record = {}
    for i in cases if cases is not None else range(shard, len(signatures), stride):
        state = core["instance"](4, signatures[i])
        bounds = [(8, 8)] * 33
        state.propagate(bounds)
        support(state, bounds, core["lib"]["Impossible"])
        clauses, _, _ = core["host"]["solve"](
            state, bounds, "glucose4", 0, compile_only=True, neighborhoods=True,
            clique_cuts=True, maximal_links=4, density_roots=4,
            symmetries=core["relabelings"](4, signatures[i]), balanced_roots=4, balanced_pairs=6,
        )
        trace = HERE / "balanced-four-archives" / f"links-4-case-{i}" / "proof.drat.gz"
        with gzip.open(trace, "rt", encoding="ascii") as stream:
            lines = [row.strip() for row in stream if not row.startswith("d ")]
        check(clauses, lines)
        additions = len(lines)
        record[i] = len(clauses), additions
        if cases is not None:
            print(i, "complete", len(clauses), additions, flush=True)
        if len(record) % 5 == 0:
            print(shard, len(record), sum(values[1] for values in record.values()), flush=True)
    print(shard, "complete", len(record), sum(values[1] for values in record.values()), flush=True)
    label = f"balanced-four-check-{shard}" if cases is None else "balanced-four-extra-" + "-".join(map(str, cases))
    (HERE / f"{label}.json").write_text(json.dumps(record) + "\n", encoding="ascii")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("shard", type=int)
    cli.add_argument("stride", type=int)
    cli.add_argument("--cases", type=int, nargs="+")
    options = cli.parse_args()
    replay(options.shard, options.stride, options.cases)
