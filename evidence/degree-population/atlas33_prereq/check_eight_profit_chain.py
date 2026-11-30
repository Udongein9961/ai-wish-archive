"""Cross-check the finite coverage and scope of the eight-pair profit-eleven chain."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import gzip
import json
import runpy


AUDIT = Path(__file__).resolve().parents[1]
SAIL = AUDIT.parents[1] / "sail"

if not __debug__:
    raise RuntimeError("Run the coverage checker with Python assertions enabled")


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def gz_rows(path):
    with gzip.open(path, "rt", encoding="utf-8") as source:
        yield from map(json.loads, source)


def profile_key(row):
    return tuple(row.get(str(i), 0) for i in range(6, 11))


def profile_set(path):
    return {profile_key(row) for row in read(path)["signedProfiles"]}


def population_scope():
    previous = None
    retained = []
    for i, (name, stride, historical) in enumerate((
        ("block-count-proof", 8, "high-profit"),
        ("deficit-one-delta", 2, "high-profit"),
        ("deficit-two-delta", 2, "perfect-cut"),
        ("deficit-three-delta", 4, "three-deficit"),
    )):
        records = {}
        for shard in range(stride):
            path = AUDIT / f"33-{name}-{shard}-of-{stride}.jsonl"
            for j, row, result in map(json.loads, path.read_text(encoding="utf-8").splitlines()):
                assert j not in records
                records[j] = profile_key(row), result
        if i:
            assert {row for row, _ in records.values()} == original
        else:
            assert set(records) == set(range(1120))
        profiles = {row for row, result in records.values() if result == {"retained": True}}
        assert len(profiles) == 140 - i
        if i:
            assert profiles < previous
        else:
            original = profiles
            assert original == profile_set(AUDIT / "33-published-local-caps.json")
        previous = profiles
        retained.append(profiles)
        old = profile_set(SAIL / f"maximum-eight-{historical}33.json")
        assert profiles <= old
        for row in profiles:
            assert max(row[0], row[4]) <= 4
            assert abs(sum((j-2)*n for j, n in enumerate(row))) <= 18
        print("populations", i, len(profiles), "historical", len(old), flush=True)
    assert previous == profile_set(AUDIT / "33-block-caps-deficit3.json")
    for expected, historical in ((retained[1], "perfect-cut"), (retained[2], "two-deficit")):
        old = profile_set(SAIL / f"maximum-eight-{historical}33.json")
        assert expected <= old


def graph_scope():
    forest = runpy.run_path(str(SAIL / "common-edge-forest.py"))
    fresh_graphs = []
    fresh_receipt = forest["generate"](fresh_graphs)
    assert fresh_receipt == read(SAIL / "common-edge-forest.json")
    assert fresh_graphs == read(SAIL / "common-edge-graphs.json")
    source = forest["old"]
    selections = read(AUDIT / "33-atlas-complete-rebuild-index.json")
    delta_targets = read(AUDIT / "33-atlas-rebuild-targets.json")
    former_cover = read(AUDIT / "33-atlas-cover-current.json")
    snap2 = read(SAIL / "common-eight-star-filter2.json")
    snap3 = read(SAIL / "common-eight-star-filter3.json")
    for a, b in ((8, 8), (9, 8)):
        key = f"{a},{b}"
        possible = {
            i for i, (g, _, _) in enumerate(fresh_graphs)
            if len(g) == 7 and source["matching_cover"](g, 9-2*(a+b-16))
        }
        shared = read(SAIL / f"common-edge-anchors7-{a}-{b}.json")
        unit = {i for cell in shared.values() for i in cell["unit"] + cell["fixed"]}
        open_cases = {i for cell in shared.values() for i in cell["open"]}
        assert not (unit & open_cases)
        assert len(unit) + len(open_cases) == len(possible) == snap3[key]["total"]
        assert possible == unit | open_cases and open_cases == set(former_cover[key]["open"])
        targets = open_cases - set(snap3[key]["open"])
        assert targets == set(delta_targets[key]["open"]) == set(map(int, selections[key]))
        covered = defaultdict(list)
        total_proof_lines = 0
        for label, batch, goal, shards in (
            ("", 12, targets, 4),
            ("round2-", 3, set(read(AUDIT / "33-atlas-round2-targets.json")[key]["open"]), 3),
            ("round3-", 1, set(read(AUDIT / "33-atlas-round3-targets.json")[key]["open"]), 2),
        ):
            assert goal <= targets
            for shard in range(shards):
                path = AUDIT / f"33-atlas-{label}{a}-{b}-{shard}.jsonl.gz"
                for group, selection, ids, trace in gz_rows(path):
                    pool = [i for i in shared[str(group)]["open"] if i in goal]
                    assert ids == pool[batch*selection:batch*(selection+1)]
                    partition = group if label == "round3-" else group + 3*selection
                    assert partition % shards == shard
                    assert trace[-1] == "0"
                    total_proof_lines += len(trace)
                    for i in ids:
                        covered[i].append([path.name, group, selection])
        if a == b:
            path = AUDIT / "33-atlas-88-64-direct.jsonl.gz"
            (i, r, s, g, trace), = gz_rows(path)
            assert (i, r, s) == (64, 8, 8) and g == fresh_graphs[64][0]
            assert trace[-1] == "0"
            total_proof_lines += len(trace)
            covered[64].append([path.name, -1, -1])
        assert set(covered) == targets
        for i, locations in covered.items():
            expected = selections[key][str(i)]
            if i == 64 and a == b:
                assert len(expected) == 1 and expected[0][0] == locations[0][0]
            else:
                assert {tuple(x) for x in expected} == {tuple(x) for x in locations}
        assert possible - unit - set(covered) == set(snap3[key]["open"]) <= set(snap2[key]["open"])
        duplicates = sum(len(rows)-1 for rows in covered.values())
        print("endpoint atlas", key, len(possible), "unit", len(unit), "delta", len(covered),
              "duplicate proofs", duplicates, "grouped trace lines", total_proof_lines,
              "remaining", len(snap3[key]["open"]), flush=True)

    allowed_ten = {i for i, (g, _, _) in enumerate(fresh_graphs)
                   if len(g) == 7 and source["matching_cover"](g, 5)}
    local_ten = {i for i in allowed_ten if all(
        (fresh_graphs[i][0][x] & fresh_graphs[i][0][y]).bit_count() <= 1
        for x, y in combinations(range(7), 2) if fresh_graphs[i][0][x] >> y & 1)}
    print("endpoint atlas 10,8", len(allowed_ten), "after universal-ten", len(local_ten),
          flush=True)


def terminal_scope():
    audit = runpy.run_path(str(SAIL / "fourteen-signature-audit.py"))
    zero = runpy.run_path(str(SAIL / "neighborhood-zero-blocks.py"))
    signings = read(SAIL / "neighborhood-orbits-31.json")["8"]
    caps = read(SAIL / "neighborhood-zero-blocks.json")["8"]
    canonical = {}
    for m, mass in signings:
        key, fresh_mass = audit["canonical"](m)
        assert key not in canonical and mass == fresh_mass
        canonical[key] = mass
        assert caps[str(m)] == zero["optimum"](zero["triangles"](8, m))
    assert len(canonical) == len(caps) == 243 and sum(canonical.values()) == 2**21
    expected = {int(m) for m, cap in caps.items() if cap >= 12}
    assert len(expected) == 23
    gen = runpy.run_path(str(SAIL / "balanced-profit-types33.py"))
    types = gen["types"](read(SAIL / "maximum-eight-three-deficit33.json")["signedProfiles"], 9)
    assert len(types) == 6871 and list(map(list, types)) == read(SAIL / "balanced-profit-types33.json")
    relevant = [r for r in types if r[1]-r[0] >= 12]
    assert len(relevant) == 1394 and set(r[0] for r in relevant) <= set(range(3, 11))
    print("signings", len(canonical), "orbit mass", sum(canonical.values()),
          "capacity at least twelve", len(expected), "types", len(types),
          "types at profit at least twelve", len(relevant), flush=True)
    direct = {}
    for path in sorted(AUDIT.glob("balanced-profit12-rebuilt-[0-2].jsonl.gz")):
        for m, proof in gz_rows(path):
            assert m not in direct and proof[-1] == "0"
            direct[m] = len(proof)
    separated = {}
    for path in sorted(AUDIT.glob("balanced-profit12-separated-*.json.gz")):
        (book,) = gz_rows(path)
        m = book["mask"]
        assert m not in separated and book["profit"] == 12 and book["open"] is None
        assert book["proof"][-1] == "0"
        separated[m] = len(book["proof"])
    assert len(direct) == 12 and sum(direct.values()) == 3937
    assert len(separated) == 6 and sum(separated.values()) == 27957
    host = runpy.run_path(str(SAIL / "profit-pattern-host33.py"))
    orbit = runpy.run_path(str(SAIL / "profit-deletion-orbits33.py"))
    lookup = host["proj"]["graph_lookup"]()
    orbit_masks = set()
    totals = Counter()
    for path in sorted(AUDIT.glob("balanced-profit12-orbits-*.json.gz")):
        (book,) = gz_rows(path)
        m = book["mask"]
        assert m not in orbit_masks and book["profit"] == 12 and book["geometric"]
        assert book["proof"][-1] == "0" and not book.get("leafSupport")
        orbit_masks.add(m)
        adj = audit["marked"](m)
        _, permutations = orbit["inventory"](m, {edge for edge in adj if edge[0]//2 != edge[1]//2})
        assert permutations
        labeled = set()
        expected_hosts = set()
        for word, count in book["orbits"]:
            words = orbit["orbit"](word, permutations)
            assert word == words[0] and len(words) == count and not labeled.intersection(words)
            labeled.update(words)
            G = host["graph"](m, word)
            reason, data = host["bounds"](G, word, 12, types, lookup)
            degrees = [0] if reason else [d for d in range(6, 11) if data[0][data[1]] >> (d-6) & 1]
            expected_hosts.update((word, d) for d in degrees)
        found = set()
        for word, degree, proof in gz_rows(AUDIT / f"balanced-profit12-host-{m}.jsonl.gz"):
            assert (word, degree) not in found
            found.add((word, degree))
            if isinstance(proof, list):
                assert proof[-1] == "0"
                totals["rup"] += len(proof)
            else:
                totals["propagation"] += 1
        assert found == expected_hosts
        totals["hosts"] += len(found)
        print("terminal sign", m, len(book["orbits"]), "orbits", len(labeled), "labeled",
              len(found), "hosts", flush=True)
    assert expected == set(direct) | set(separated) | orbit_masks
    assert len(orbit_masks) == 5 and len(direct) + len(separated) + len(orbit_masks) == len(expected)
    assert totals == {"hosts": 74, "rup": 41864, "propagation": 1}
    print("terminal archive scope", len(direct), len(separated), len(orbit_masks),
          dict(totals), flush=True)


if __name__ == "__main__":
    population_scope()
    graph_scope()
    terminal_scope()
