"""Regenerate six-clique signatures under the order-31 codegree-seven premise."""

import argparse
from collections import Counter
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[1] / "sail"
SIX = run_path(str(SAIL / "six-balanced-stars.py"))


def root_degrees():
    raw = json.loads((HERE / "31-positive-deficit-published-counts.json").read_text())["signedProfiles"]
    profiles = [{int(k): v for k, v in p.items()} for p in raw]
    profiles.extend([{15 - k: v for k, v in p.items()} for p in profiles])
    for ordered in combinations_with_replacement(range(5, 11), 6):
        a, b = ordered[-1], ordered[-2]
        if a + b > 16 or 2 * (a - 5) + (b - 5) > 10:
            continue
        need = Counter(ordered)
        if any(all(pop.get(d, 0) >= n for d, n in need.items()) for pop in profiles):
            yield ordered[::-1]


def signatures(families):
    current = {(): {(0,) * 10}}
    for width in range(1, 7):
        bit = 1 << (width - 1)
        updated = {}
        for prefix in sorted({d[:width] for d in families}):
            latest = prefix[-1]
            limits = [(bit | 1 << j, max(0, 2 * (latest + d) - 30), min(2, latest - 5, d - 5))
                      for j, d in enumerate(prefix[:-1])]
            limits.extend((bit | sum(1 << j for j in js), 0, cap)
                          for k, cap in ((3, 2), (4, 1), (5, 0))
                          for js in combinations(range(width - 1), k - 1))
            transforms = SIX["equal_degree_maps"](prefix)
            states = set()
            for old in current.get(prefix[:-1], ()):
                groups = tuple(sorted(Counter(old).items()))
                for counts in SIX["distributions"](groups, 2 * (latest - 5)):
                    proposed = tuple(x | (bit if i < amount else 0)
                                     for (x, n), amount in zip(groups, counts) for i in range(n))
                    if any(not lo <= sum(x & mask == mask for x in proposed) <= hi
                           for mask, lo, hi in limits):
                        continue
                    if not all(SIX["pairable"](proposed, 1 << i) for i in range(width)):
                        continue
                    states.add(min(tuple(sorted(table[x] for x in proposed)) for table in transforms))
            if states:
                updated[prefix] = states
        print(width, len(updated), sum(map(len, updated.values())), flush=True)
        current = updated
    return current


def five_root_groups(rows):
    choices = []
    popularity = Counter()
    for degrees, sig in rows:
        options = set()
        for hidden, degree in enumerate(degrees):
            visible = degrees[:hidden] + degrees[hidden + 1:]
            low = (1 << hidden) - 1
            masks = tuple((m & low) | ((m >> 1) & ~low) for m in sig)
            normalized = min(tuple(sorted(table[x] for x in masks)) for table in SIX["equal_degree_maps"](visible))
            options.add((degree, normalized))
        choices.append(options)
        popularity.update(options)
    groups = {}
    for i, options in enumerate(choices):
        choice = min(options, key=lambda x: (-popularity[x], x))
        groups.setdefault(choice, []).append(i)
    print("five-root groups", len(groups), "full signatures", sum(map(len, groups.values())), flush=True)
    return [(degree, masks, members) for (degree, masks), members in sorted(groups.items())]


def write_or_compare(name, rows, verify):
    path = HERE / name
    encoded = json.dumps(rows, separators=(",", ":")) + "\n"
    if verify:
        if json.loads(path.read_text()) != json.loads(encoded):
            raise ValueError(f"Rebuilt data disagree with {name}")
    else:
        path.write_text(encoded)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    families = list(root_degrees())
    print("degree families", dict(sorted(Counter(ds[0] for ds in families).items())), flush=True)
    states = signatures(families)
    totals = Counter()
    rows = []
    for degrees, group in sorted(states.items()):
        totals[degrees[0]] += len(group)
        rows.extend((degrees, s) for s in sorted(group))
    print("signature counts by maximum degree", dict(sorted(totals.items())), flush=True)
    if len(rows) != 19853:
        raise ValueError("Unexpected six-clique census size")
    write_or_compare("31-six-from83-signatures.json", rows, args.verify)
    groups = five_root_groups(rows)
    if len(groups) != 2141:
        raise ValueError("Unexpected five-root group count")
    write_or_compare("31-six-from83-five-root-groups.json", groups, args.verify)
