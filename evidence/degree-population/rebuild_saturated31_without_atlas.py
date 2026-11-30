"""Regenerate packed saturated eight-sides using only elementary edge geometry."""

import argparse
from itertools import combinations, permutations
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[1] / "sail"
CORE = run_path(str(SAIL / "seven-perfect-strong31.py"))
NEAR = run_path(str(SAIL / "near-clique-edge.py"))
ORBITS = run_path(str(SAIL / "seven-perfect-orbits31.py"))
PAIR = run_path(str(SAIL / "seven-side-pair-lists31.py"))["external_bounds"]


def elementary_spoke_table():
    result = np.zeros(1 << 15, dtype=np.uint8)
    pairs = tuple(combinations(range(6), 2))
    for degree, bit in ((7, 1), (8, 2)):
        capacity = 31 + 7 - 2 * (8 + degree)
        graphs = [g for g in NEAR["shapes"](6, False, capacity)
                  if NEAR["spect"]["matching_cover"](g, capacity)]
        print("degree", degree, "elementary ordinary graphs", len(graphs), flush=True)
        for g in graphs:
            for image in permutations(range(6)):
                word = sum(1 << i for i, (x, y) in enumerate(pairs) if g[image[x]] >> image[y] & 1)
                result[word] |= bit
    return result


def run(shard, stride, replay=False):
    table = elementary_spoke_table()
    masks = json.loads((SAIL / "neighborhood-orbits-31.json").read_text())["8"]
    if shard == 0:
        generated = CORE["core"]["native"]["orbits"](8)
        if len(generated) != 243 or generated != [tuple(row) for row in masks]:
            raise ValueError("Regenerated switching classes do not match the eight-pair cover")
    previous = set(json.loads((SAIL / "seven-strong-high14-catalog31.json").read_text())["members"])
    archive = HERE / f"31-saturated14-elementary-{shard}-of-{stride}.jsonl"
    all_cases = missing = excluded = 0
    results = []
    for i in range(shard, len(masks), stride):
        sign, _ = masks[i]
        record = CORE["enumerate_side"](sign, table, packing=True, packing_floor=14)
        cases, outside = record["found"], []
        all_cases += len(cases)
        for word, _, _ in cases:
            if f"{i}/{word}" in previous:
                continue
            adj = ORBITS["graph"](sign, word)
            bounds = PAIR(adj, order=31, stop_at_bad=True)
            bad = next(((x, y, lo, hi) for (x, y), (lo, hi) in bounds.items() if lo > hi), None)
            outside.append((word, bad))
        missing += len(outside)
        excluded += sum(bad is not None for _, bad in outside)
        results.append((i, len(cases), outside))
        if cases:
            print(i, len(cases), "outside old atlas", len(outside), flush=True)
    payload = "".join(json.dumps(row, separators=(",", ":")) + "\n" for row in results)
    if replay:
        if archive.read_text(encoding="ascii") != payload:
            raise ValueError("Regenerated saturated case cover does not match the archive")
    else:
        with archive.open("x", encoding="ascii") as output:
            output.write(payload)
    print(len(results), "signs", all_cases, "packable", missing, "additional", excluded, "pair contradictions", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shard", type=int)
    parser.add_argument("stride", type=int)
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    if not 0 <= args.shard < args.stride:
        parser.error("require 0 <= shard < stride")
    run(args.shard, args.stride, args.replay)
