"""Regenerate the saturated eight-pair graph cover without the historical routing table."""

import argparse
from collections import Counter, defaultdict
import json

from rebuild_saturated31_delta_rows import blue_packing_cap, degree_rows, degree_support
from rebuild_saturated31_without_atlas import CORE, HERE, ORBITS, PAIR, SAIL, elementary_spoke_table


def verify_isomorphism(graph, other, image):
    return (sorted(image) == list(range(16))
            and all(image[x] ^ 1 == image[x ^ 1] for x in range(16))
            and all((graph[x] >> y) & 1 == (other[image[x]] >> image[y]) & 1
                    for x in range(16) for y in range(16)))


def run(shard, stride):
    table = elementary_spoke_table()
    masks = json.loads((SAIL / "neighborhood-orbits-31.json").read_text())["8"]
    if shard == 0:
        regenerated = CORE["core"]["native"]["orbits"](8)
        if len(regenerated) != 243 or regenerated != [tuple(row) for row in masks]:
            raise ValueError("Unexpected cover of eight-pair switchings")
    catalog = json.loads((HERE / "31-saturated14-elementary-corrected-catalog.json").read_text())
    rows = degree_rows(corrected=True)
    if json.loads(json.dumps(rows)) != catalog["rows"]:
        raise ValueError("Unexpected saturated degree rows")
    representatives = defaultdict(list)
    for i, (_, _, graph, allowed, support) in enumerate(catalog["graphs"]):
        if shard == 0 and degree_support(graph, blue_packing_cap(graph), rows) != (allowed, support):
            raise ValueError((i, "Unexpected degree domains"))
        color = ORBITS["colors"](graph)
        representatives[tuple(sorted(color))].append((i, graph, color))
    summaries = {}
    hits = Counter()
    for i in range(shard, len(masks), stride):
        sign, _ = masks[i]
        cases = CORE["enumerate_side"](sign, table, packing=True, packing_floor=14)["found"]
        conflicts = 0
        for word, *_ in cases:
            graph = ORBITS["graph"](sign, word)
            color = ORBITS["colors"](graph)
            for j, other, other_color in representatives[tuple(sorted(color))]:
                image = ORBITS["isomorphism"](graph, other, color, other_color)
                if image is None:
                    continue
                if not verify_isomorphism(graph, other, image):
                    raise ValueError((i, word, j, "Invalid marked isomorphism"))
                hits[j] += 1
                break
            else:
                bounds = PAIR(graph, order=31, stop_at_bad=True)
                if not any(lo > hi for lo, hi in bounds.values()):
                    raise ValueError((i, word, "No pair contradiction or covered representative"))
                conflicts += 1
        summaries[i] = {"packed": len(cases), "opposedPair": conflicts}
        if cases:
            print(i, summaries[i], flush=True)
    name = HERE / f"31-saturated14-elementary-standalone-{shard}-of-{stride}.json"
    name.write_text(json.dumps({"signings": summaries, "representativeHits": dict(sorted(hits.items()))},
                               separators=(",", ":")) + "\n")
    print(len(summaries), "signings", sum(v["packed"] for v in summaries.values()), "packed cases",
          sum(v["opposedPair"] for v in summaries.values()), "pair conflicts", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shard", type=int)
    parser.add_argument("stride", type=int)
    args = parser.parse_args()
    if not 0 <= args.shard < args.stride:
        parser.error("require 0 <= shard < stride")
    run(args.shard, args.stride)
