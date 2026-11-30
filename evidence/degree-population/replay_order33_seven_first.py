"""Replay the six packing-family cases with order-33 seven-side profit at least eleven."""

import json
from pathlib import Path
from runpy import run_path

from rebuild_seven_profit33_from140 import blue_packing_cap


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[1] / "sail"


def main():
    table = json.loads((HERE / "33-seven-profit10-from140.json").read_text(encoding="utf-8"))
    cases = {i for i, (_, word, adjacency, _, _) in enumerate(table["graphs"])
             if blue_packing_cap(adjacency) - word.bit_count() >= 11}
    if cases != {45, 46, 49, 55, 92, 93, 94}:
        raise ValueError("The profit-eleven graph cover changed")
    rows = table["rows"]
    for i in cases:
        _, word, _, _, ids = table["graphs"][i]
        table["graphs"][i][4] = [j for j in ids if rows[j][2] - word.bit_count() >= 11]
    archive = HERE / "33-seven-profit11-from140-mates-pack"
    family = run_path(str(SAIL / "packing-family-exterior.py"))["run"]
    for i in sorted(cases - {92}):
        roots = json.loads((archive / f"g{i}" / "tree.json").read_text(encoding="utf-8"))
        root_length = len("h11")  # Every supported internal block count is double-digit.
        depth = max(len(name) - root_length for name in roots)
        replay = family(table, i, 33, archive, True, depth, mate_transport=True, small_set_cuts=False)
        if not replay["closed"]:
            raise ValueError(f"Packing family did not close for graph {i}")
        print(i, replay, flush=True)
    print("6 packing-family graphs closed; graph 92 uses the separate fixed-packing replay", flush=True)


if __name__ == "__main__":
    main()
