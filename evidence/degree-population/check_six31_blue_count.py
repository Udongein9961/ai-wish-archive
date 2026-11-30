"""Exclude order-31 six-clique projections by exact exterior blue-block counts.

For a point outside a red six-clique, let S be its red neighbors in the
clique and r its red block degree. Exactly 6 - |S| blue blocks through the
point meet the clique, each in one vertex. Thus 9 - r + |S| blue blocks
through the point are entirely outside the clique. The signatures of the
three points of any such block cover the clique, since a missed clique
point would center a sail. The available partners counted below can each
occur at most once through the point. This gives a lower bound on r.

After removing the six clique vertices from a degree population, the
capacity above each threshold must meet the demand given by these bounds.
Test all available populations for each reconstructed sixth row.
"""

import argparse
from collections import Counter
import json

from check_six31_from83 import HERE, exact_hidden_rows, outside_final_profiles


PRIVATE = [mask for mask in range(64) if mask.bit_count() == 2]
THRESHOLDS = (7, 8, 9)


def exterior_blue_degree_lower_bounds(signature):
    masks = PRIVATE + signature
    covers = [0] * 64
    for vertex, mask in enumerate(masks):
        subset = mask
        while True:
            covers[subset] |= 1 << vertex
            if subset == 0:
                break
            subset = (subset - 1) & mask
    for x, mask in enumerate(masks):
        available = sum(
            x != y and bool(covers[63 ^ (mask | other)] & ~((1 << x) | (1 << y)))
            for y, other in enumerate(masks)
        )
        yield 9 + mask.bit_count() - available // 2


def projection_counts(group, full, profiles):
    hidden, signature, members = group
    visible = [5 + sum(mask >> k & 1 for mask in signature) // 2 for k in range(5)]
    roots = Counter(visible + [hidden])
    capacities = [tuple(sum(p[d] - roots[d] for d in range(k, 10)) for k in THRESHOLDS)
                  for p in profiles if all(p[d] >= n for d, n in roots.items())]
    rows = exact_hidden_rows(hidden, signature, members, full)
    if len(signature) != 10 or not rows:
        raise ValueError("Missing exterior signatures or hidden rows")
    retained = 0
    for row in rows:
        full_signature = [mask | (red << 5) for mask, red in zip(signature, row)]
        lower = tuple(exterior_blue_degree_lower_bounds(full_signature))
        demand = tuple(sum(bound >= k for bound in lower) for k in THRESHOLDS)
        if max(lower) <= 9 and any(all(a <= b for a, b in zip(demand, cap)) for cap in capacities):
            retained += 1
    return len(rows), retained


def load_inputs():
    groups = json.loads((HERE / "31-six-from83-five-root-groups.json").read_text())
    full = json.loads((HERE / "31-six-from83-signatures.json").read_text())
    profiles = outside_final_profiles()
    if (len(groups) != 2141 or len(full) != 19853 or len(profiles) != 78
            or any(sum(p) != 31 or any(p[:6] + p[10:]) for p in profiles)):
        raise ValueError("Unexpected census or degree range")
    return groups, full, profiles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shards", nargs="+", type=int, choices=range(8), required=True)
    parser.add_argument("--exclude", nargs="+", type=int)
    args = parser.parse_args()
    groups, full, profiles = load_inputs()
    ids = set(range(len(groups)))
    selected = {i for i in ids if i % 8 in args.shards}
    requested = set(args.exclude or selected)
    if not requested <= selected:
        parser.error("all requested exclusions must be in the selected shards")
    excluded = []
    for i in sorted(requested):
        rows, retained = projection_counts(groups[i], full, profiles)
        if not retained:
            excluded.append(i)
            print(i, "excluded", rows, "hidden rows", flush=True)
        elif args.exclude is not None:
            raise ValueError(f"Projection {i} retains {retained} hidden rows")
    print(len(excluded), "of", len(requested), "projections excluded by exterior blue degree counts")


if __name__ == "__main__":
    main()
