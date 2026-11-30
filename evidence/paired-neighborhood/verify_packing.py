"""Replay the degree-five and eight-pair packing refutations without searching."""

import gzip
import json
from pathlib import Path
from runpy import run_path

from check_rup import check

HERE = Path(__file__).resolve().parent


def replay(directory, formulas, expected):
    total = 0
    count = 0
    for case, clauses in enumerate(formulas):
        with gzip.open(HERE / directory / f"g{case}.json.gz", "rt", encoding="utf-8") as stream:
            trace = json.load(stream)["proof"]
        check(clauses, trace)
        count += 1
        total += len(trace)
        print(f"{directory} case {case}: {len(trace)} checked additions", flush=True)
    if count != expected:
        raise ValueError(f"Expected {expected} cases, checked {count}")
    print(f"{directory}: {count} refutations, {total} RUP additions", flush=True)


def main():
    paired = run_path(str(HERE / "paired-internal-maximum.py"))
    eight = run_path(str(HERE / "eight-side-sampling.py"))
    replay("seven-pair-degree-five-proofs",
           (paired["problem"](7, 5, 16, shape, 8)[0] for shape in paired["shapes"](7, 5)), 7)
    replay("eight-pair-24-proofs",
           (eight["formula"](24, shape, 8)[0] for shape in paired["shapes"](8, 5)), 11)


if __name__ == "__main__":
    main()
