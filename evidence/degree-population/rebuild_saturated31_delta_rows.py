"""Prepare exterior-incidence cases admitted by the broader saturated-side geometry."""

import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import json

from rebuild_saturated31_without_atlas import HERE, NEAR, ORBITS, PAIR, SAIL
from rebuild_seven_profit33_from140 import blue_packing_cap, compositions, domain_check


DEGREES = tuple(range(5, 11))


def degree_rows(corrected=False):
    raw = json.loads((HERE / "31-positive-deficit-published-counts.json").read_text())["signedProfiles"]
    profiles = {tuple(p.get(str(15 - k if flip else k), 0) for k in DEGREES) for p in raw for flip in (False, True)}
    rows = []
    for pop in sorted(profiles):
        if not pop[3]:
            continue
        total_red = sum(k * n for k, n in zip(DEGREES, pop))
        if total_red % 3:
            raise ValueError("Nonintegral number of red blocks")
        free = tuple(n - (k == 8) for k, n in zip(DEGREES, pop))
        for leaves in compositions((0, 0, *free[2:]), 16):
            red_inside = sum(k * n for k, n in zip(DEGREES, leaves))
            red_outside = total_red - red_inside - 8
            blocks = red_inside - total_red // 3 - 28
            if corrected:
                # X spans 56 red pairs. Its cross red edges number 2*s_X-128.
                # Y therefore spans 64+s_Y-s_X red and 27+s_X-s_Y blue pairs.
                deficit = 22 - red_inside + red_outside
                maximum = sum(min(7, 15 - k) * (n - in_side) for k, n, in_side in zip(DEGREES, free, leaves))
            else:
                # Retain the exact original row subset for replaying its existing certificates.
                deficit = red_inside - red_outside - 15
                maximum = sum(min(7, k) * (n - in_side) for k, n, in_side in zip(DEGREES, free, leaves))
            if 14 <= blocks <= 23 and deficit >= 1 and 0 <= 2 * (49 - deficit) <= maximum:
                rows.append((pop, leaves, blocks))
    return rows


@lru_cache(None)
def possible_degrees(graph):
    return sum(1 << (k - 5) for k in (7, 8, 9) if NEAR["spect"]["matching_cover"](graph, 38 - 2 * (8 + k)))


def root_domains(adj):
    allowed = []
    for x, red in enumerate(adj):
        common = [y for y in range(16) if y != (x ^ 1) and red >> y & 1]
        if len(common) != 6:
            raise ValueError("A saturated spoke does not have six ordinary common neighbors")
        local = tuple(sum(1 << i for i, z in enumerate(common) if adj[y] >> z & 1) for y in common)
        allowed.append(possible_degrees(local))
    return allowed


def verify_isomorphism(adj, old, perm):
    if sorted(perm) != list(range(16)) or any(perm[x ^ 1] != (perm[x] ^ 1) for x in range(16)):
        raise ValueError("Label change is not a marked isomorphism")
    if any((adj[x] >> y) & 1 != (old[perm[x]] >> perm[y]) & 1 for x in range(16) for y in range(16)):
        raise ValueError("Label change did not preserve colors")


def degree_support(adj, packing, rows):
    domain = domain_check(adj, 31, 7, root_domains(adj))
    allowed = [0] * 16
    support = []
    for j, (_, leaves, blocks) in enumerate(rows):
        if blocks > packing:
            continue
        masks = domain(leaves)
        if masks is not None:
            support.append(j)
            allowed = [a | b for a, b in zip(allowed, masks)]
    return allowed, support


def run(replay=False, corrected=False, new_only=False):
    input_rows = []
    for shard in range(4):
        file = HERE / f"31-saturated14-elementary-{shard}-of-4.jsonl"
        input_rows.extend(json.loads(line) for line in file.read_text().splitlines())
    if sorted(i for i, _, _ in input_rows) != list(range(243)):
        raise ValueError("Incomplete saturated-side signing cover")
    masks = json.loads((SAIL / "neighborhood-orbits-31.json").read_text())["8"]
    shapes = defaultdict(list)
    reps = []
    historical = json.loads((SAIL / "seven-strong-high14-catalog31.json").read_text())
    original = historical["graphs"]
    for key, (i, perm) in historical["members"].items():
        j, word = map(int, key.split("/"))
        verify_isomorphism(ORBITS["graph"](masks[j][0], word), original[i][2], perm)
    coverage = Counter()
    for i, word, adj, *_ in original:
        bounds = PAIR(adj, order=31, stop_at_bad=True)
        if any(lo > hi for lo, hi in bounds.values()):
            coverage["old pair conflicts"] += 1
            continue
        packing = blue_packing_cap(adj)
        if packing < 14:
            coverage["old insufficient packing"] += 1
            continue
        color = ORBITS["colors"](adj)
        shapes[tuple(sorted(color))].append(len(reps))
        reps.append((adj, color, [(i, word, list(range(16)))], packing))
    for i, _, cases in sorted(input_rows):
        for word, bad in cases:
            if bad is not None:
                continue
            adj = ORBITS["graph"](masks[i][0], word)
            color = ORBITS["colors"](adj)
            group = shapes[tuple(sorted(color))]
            for indices in group:
                old, old_color, members, _ = reps[indices]
                perm = ORBITS["isomorphism"](adj, old, color, old_color)
                if perm is not None:
                    verify_isomorphism(adj, old, perm)
                    members.append((i, word, perm))
                    break
            else:
                group.append(len(reps))
                reps.append((adj, color, [(i, word, list(range(16)))], blue_packing_cap(adj)))
    rows = degree_rows(corrected)
    if new_only:
        historical_rows = set(degree_rows())
        rows = [row for row in rows if row not in historical_rows]
    graphs = []
    membership = []
    for adj, _, members, packing in reps:
        i, word, _ = members[0]
        allowed, support = degree_support(adj, packing, rows)
        graphs.append((i, word, adj, allowed, support))
        membership.append(members)
    variant = "delta" if new_only else "corrected" if corrected else "all"
    path = HERE / f"31-saturated14-elementary-{variant}-catalog.json"
    payload = json.dumps({"graphs": graphs, "rows": rows, "members": membership}, separators=(",", ":")) + "\n"
    if replay:
        if path.read_text() != payload:
            raise ValueError("Regenerated graph and degree row cover does not match the archive")
    else:
        path.write_text(payload)
    print(dict(coverage), "graphs", len(graphs), "degree rows", len(rows), "nonempty supports", sum(bool(row[-1]) for row in graphs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true")
    profile = parser.add_mutually_exclusive_group()
    profile.add_argument("--corrected", action="store_true", help="use the justified degree-row domain")
    profile.add_argument("--new-rows-only", action="store_true", help="select corrected rows missing from the old subset")
    args = parser.parse_args()
    run(args.replay, args.corrected or args.new_rows_only, args.new_rows_only)
