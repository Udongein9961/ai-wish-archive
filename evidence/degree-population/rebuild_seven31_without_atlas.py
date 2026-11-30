"""Build high-profit seven-side degree rows without the hereditary graph atlas."""

from collections import Counter
import argparse
import json

from rebuild_seven_profit33_from140 import HERE, blue_packing_cap, compositions, domain_check, local_diagrams


DEGREES = tuple(range(5, 11))


def previews(saturated_cap):
    raw = json.loads((HERE / "31-positive-deficit-published-counts.json").read_text())["signedProfiles"]
    profiles = {tuple(p.get(str(15 - k if flip else k), 0) for k in DEGREES) for p in raw for flip in (False, True)}
    tables = [[] for _ in range(7)]
    for pop in sorted(profiles):
        if not pop[2]:
            continue
        total_red = sum(k * n for k, n in zip(DEGREES, pop))
        if total_red % 3:
            raise ValueError("Nonintegral number of red blocks")
        free = tuple(n - (k == 7) for k, n in zip(DEGREES, pop))
        for leaves in compositions(free, 14):
            sx = sum(k * n for k, n in zip(DEGREES, leaves))
            sy = total_red - sx - 7
            max_degree_sum = sum(min(7, 15 - k) * (n - ins) for k, n, ins in zip(DEGREES, free, leaves))
            for d in range(1, 7):
                blocks = d + sx - total_red // 3 - 21
                other_deficit = sy - sx - d
                if 10 + d <= blocks <= 16 and 0 <= 2 * (64 - other_deficit) <= max_degree_sum:
                    if saturated_cap is None or other_deficit != 8 or 28 - blocks <= saturated_cap:
                        tables[d].append((pop, leaves, blocks))
    return tables


def run(saturated_cap, verify):
    candidates = previews(saturated_cap)
    rows = {}
    diagrams = []
    counts = Counter()
    for sign, word, adj, *_ in local_diagrams():
        d = word.bit_count()
        if d == 0:
            continue
        cap = blue_packing_cap(adj)
        domain = domain_check(adj, 31, 7)
        allowed = [0] * 14
        indices = []
        for row in candidates[d]:
            _, leaves, blocks = row
            if blocks > cap or (valid := domain(leaves)) is None:
                continue
            allowed = [a | b for a, b in zip(allowed, valid)]
            indices.append(rows.setdefault(row, len(rows)))
        diagrams.append((sign, word, adj, allowed, indices))
        counts[d, bool(indices)] += 1
    if len(diagrams) != 104:
        raise ValueError("Incomplete order-31 local cover")
    suffix = "" if saturated_cap == 13 else "-unrestricted-saturated"
    path = HERE / f"31-seven-profit10-no-atlas{suffix}.json"
    result = {"rows": list(rows), "graphs": diagrams}
    if verify:
        if json.loads(path.read_text()) != json.loads(json.dumps(result)):
            raise ValueError("Seven-side graph and degree cover differs")
    else:
        path.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    print("candidate rows by deficit", [len(r) for r in candidates])
    print("distinct rows", len(rows), "diagrams by deficit and row support", sorted(counts.items()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--unrestricted-saturated", action="store_true")
    args = parser.parse_args()
    run(None if args.unrestricted_saturated else 13, args.verify)
