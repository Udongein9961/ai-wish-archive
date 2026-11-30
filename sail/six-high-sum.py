"""Enumerate the two order-33 red six-clique root profiles with sum at least 47."""
import argparse
import json
import runpy
from pathlib import Path

here = Path(__file__).parent
six = runpy.run_path(str(here / "six-balanced-stars.py"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path)
    parser.add_argument("--sum", type=int, required=True, choices=(47, 48))
    parser.add_argument("--four-signature", action="store_true")
    a = parser.parse_args()
    ds = (8,) * 5 + (a.sum - 40,)
    states, sizes = six["different_degrees"](33, [ds])
    if a.sum == 48:
        assert states == list(map(tuple, json.loads((here / "six-balanced-stars.json").read_text())["signatures"]))
    initial = len(states)
    if a.four_signature:
        states = [sig for sig in states if all(sum((other | mask) == 63 for other in sig) >= 3
                  for mask in sig if mask.bit_count() == 4)]
        print("after four-signature necessary condition", len(states), "of", initial, flush=True)
    table = dict(order=33, balanced=False, rootDegrees=ds, levelSizes=sizes, signatures=states)
    if a.four_signature:
        table["fourSignatureFilter"] = True
    a.table.write_text(json.dumps(table, separators=(",", ":")), encoding="ascii")
