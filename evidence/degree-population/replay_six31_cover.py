"""Check the union of the exact order-31 five-root proofbooks."""

import argparse
from collections import Counter
import gzip
import json

from check_six31_blue_count import load_inputs, projection_counts
from check_six31_from83 import HERE, run


BLUE_COUNT_CASES = {6: (350, 358, 398, 470, 638, 1102, 1134, 1198, 2118)}


def cover(shard, replay):
    source = json.loads((HERE / "31-six-from83-five-root-groups.json").read_text())
    if len(source) != 2141:
        raise ValueError("Unexpected projection census size")
    expected = set(range(shard, len(source), 8))
    remaining = expected.copy()
    checks = []
    for all_pairs, unique_red in ((False, False), (False, True), (True, False), (True, True)):
        tag = "five-root-6789-outside44-exact"
        if all_pairs:
            tag += "-all-pairs"
        if unique_red:
            tag += "-unique-red"
        path = HERE / f"31-six-from83-projected-{tag}-{shard}-of-8.jsonl.gz"
        if not path.exists():
            continue
        recorded = Counter()
        with gzip.open(path, "rt", encoding="ascii") as stream:
            for i, signature, proof in map(json.loads, stream):
                if i not in expected or i in recorded or signature != source[i][1]:
                    raise ValueError(f"Invalid projection record {i} in {path.name}")
                recorded[i] = len(proof)
        chosen = sorted(remaining & recorded.keys())
        remaining.difference_update(chosen)
        if chosen:
            checks.append((all_pairs, unique_red, chosen, sum(recorded[i] for i in chosen)))
    count_cases = BLUE_COUNT_CASES.get(shard, ())
    if count_cases:
        _, full, profiles = load_inputs()
        if not set(count_cases) <= expected:
            raise ValueError(f"Incorrect exterior blue count scope for shard {shard}")
        hidden_rows = 0
        for i in count_cases:
            rows, retained = projection_counts(source[i], full, profiles)
            if retained:
                raise ValueError(f"Exterior blue count leaves {retained} hidden rows at projection {i}")
            hidden_rows += rows
        count_only = remaining.intersection(count_cases)
        remaining.difference_update(count_only)
        print(shard, len(count_only), "additional projections checked by exterior blue degree counts",
              f"({hidden_rows} hidden rows checked across {len(count_cases)} projections)", flush=True)
    if replay and remaining:
        raise ValueError(f"Missing projections in shard {shard}: {sorted(remaining)}")
    for all_pairs, unique_red, chosen, _ in checks:
        if replay:
            run(shard, 8, None, 0, True, [6, 7, 8, 9], True, True, True,
                all_pairs, unique_red, chosen)
    additions = sum(item[-1] for item in checks)
    print(shard, len(expected) - len(remaining), "of", len(expected), "projections",
          additions, "replayed" if replay else "archived", "RUP additions", flush=True)
    return len(expected) - len(remaining), additions


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shards", nargs="+", type=int, choices=range(8), default=range(8))
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    if len(set(args.shards)) != len(args.shards):
        parser.error("shards must be distinct")
    totals = [cover(shard, args.replay) for shard in args.shards]
    print(sum(n for n, _ in totals), "projections", sum(m for _, m in totals), "RUP additions")
