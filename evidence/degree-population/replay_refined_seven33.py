"""Track and replay completed packing-family exclusions of seven-side profit ten."""

import argparse
from collections import Counter
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[1] / "sail"
FAMILY = run_path(str(SAIL / "packing-family-exterior.py"))["run"]


def closed(tree, key):
    node = tree.get(key, {})
    if node.get("excluded") is True or node.get("packings") == 0:
        return True
    return "split" in node and closed(tree, key + "0") and closed(tree, key + "1")


def run(shard, stride, replay):
    data = json.loads((HERE / "33-seven-profit10-from-refined.json").read_text())
    counts = Counter()
    receipt = {}
    remaining = []
    for i in range(shard, len(data["graphs"]), stride):
        _, word, _, _, ids = data["graphs"][i]
        root = f"h{10 + word.bit_count()}"
        if not ids:
            counts["no degree rows"] += 1
            continue
        for geometric in (False, True):
            tag = "-geometric" if geometric else ""
            archive = HERE / f"33-seven-profit10-from-refined-mates-pack{tag}"
            book = archive / f"g{i}" / "tree.json"
            if not book.exists():
                continue
            tree = json.loads(book.read_text())
            if not closed(tree, root):
                continue
            depth = max(len(node) - len(root) for node in tree)
            if replay:
                result = FAMILY(data, i, 33, archive, True, depth, clique_cuts=geometric,
                                mate_transport=True, small_set_cuts=geometric)
                if not result["closed"]:
                    raise ValueError((i, "Replay did not close the packings"))
                receipt[i] = {"geometric": geometric, **result}
            counts["geometric" if geometric else "basic"] += 1
            break
        else:
            remaining.append(i)
    print(shard, dict(counts), "remaining", remaining, flush=True)
    if replay:
        path = HERE / f"33-seven-profit10-refined-family-replay-{shard}-of-{stride}.json"
        path.write_text(json.dumps({"valid": receipt, "remaining": remaining}, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--slice", nargs=2, type=int, default=(0, 1))
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    shard, stride = args.slice
    if not 0 <= shard < stride:
        parser.error("require 0 <= shard < stride")
    run(shard, stride, args.replay)
