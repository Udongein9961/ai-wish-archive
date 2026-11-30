"""Record exact order-31 degree exclusions while omitting special pair lower bounds."""

import argparse
from collections import Counter
import json
from pathlib import Path
import warnings

from scipy.optimize import OptimizeWarning

from replay_population33_without_deficits import MODEL, check, generate


HERE = Path(__file__).resolve().parent


def population_model(profile, final):
    mass = 155 + 31 * 30 - 2 * sum(n * (2 * d - 15)**2 for d, n in profile.items())
    packing = MODEL["packing_test"]((), native_counts=((7, 16), (8, 23)), native_min_deficit=((7, 1),),
                                    native_profit=((7, 9),) if final else ())
    extra = dict(perfect_envelope=[13] * 17, star_profit=2, degree_triangles=True) if final else {}

    def extend(*args):
        nonlocal mass
        built = MODEL["extend"](*args, gram=True, packed=packing, maximum_w=7,
                                near_codegree_floor=False, **extra)
        if built is not None:
            mass += built[-1]
        return built

    return MODEL["base"]["test"](profile, extend, inspect_model=lambda *args: args), mass


def run(shard, stride, replay, final, resume):
    initial = list(enumerate(MODEL["base"]["profiles"](31)))
    if len(initial) != 998:
        raise ValueError("Unexpected degree-moment list size")
    if final:
        rows = json.loads((HERE / "31-positive-deficit-published-counts.json").read_text())["signedProfiles"]
        support = {tuple(sorted((int(k), n) for k, n in p.items())) for p in rows}
        candidates = [(i, p) for i, p in initial if tuple(sorted(p.items())) in support]
        if len(support) != len(candidates) or len(candidates) != 83:
            raise ValueError("Unexpected starting list for the final refinement")
    else:
        candidates = initial
    candidates = candidates[shard::stride]
    tag = "final" if final else "base"
    path = HERE / f"31-population-{tag}-exact-{shard}-of-{stride}.jsonl"
    retained = Counter()
    retained_profiles = set()
    records = []
    if replay or (resume and path.is_file()):
        records = [json.loads(line) for line in path.read_text().splitlines()]
        expected = candidates if replay else candidates[:len(records)]
        if [(i, {int(k): n for k, n in raw.items()}) for i, raw, _ in records] != expected:
            raise ValueError("Missing or repeated case in the archive")
    mode = "r" if replay else "a" if resume and path.is_file() else "x"
    with path.open(mode, encoding="ascii") as stream:
        for j, (i, profile) in enumerate(candidates):
            if resume and j < len(records):
                proof = records[j][2]
                retained[next(iter(proof))] += 1
                if proof == {"retained": True}:
                    retained_profiles.add(tuple(sorted(profile.items())))
                continue
            model, mass = population_model(profile, final)
            if replay:
                _, raw, proof = records[j]
                if {int(k): n for k, n in raw.items()} != profile:
                    raise ValueError("Degree pattern differs")
                if model is False:
                    if proof != {"empty": True}:
                        raise ValueError("Wrong empty model declaration")
                elif proof != {"retained": True}:
                    if check(model, mass, proof["weights"]) != proof["margin"]:
                        raise ValueError("Integer margin differs")
            else:
                proof = {"empty": True} if model is False else generate(model, mass)
                print(json.dumps([i, profile, proof], separators=(",", ":")), file=stream, flush=True)
            retained[next(iter(proof))] += 1
            if proof == {"retained": True}:
                retained_profiles.add(tuple(sorted(profile.items())))
    print(shard, len(candidates), dict(retained), flush=True)
    return retained, retained_profiles


def replay_cover(stride):
    for final, name, expected_counts in (
        (False, "31-positive-deficit-published-counts", {"empty": 232, "weights": 683, "retained": 83}),
        (True, "31-no-sample-with-triangles", {"weights": 38, "retained": 45}),
    ):
        counts = Counter()
        profiles = set()
        for shard in range(stride):
            results, retained = run(shard, stride, True, final, False)
            if profiles & retained:
                raise ValueError("Repeated profile across shards")
            counts.update(results)
            profiles.update(retained)
        raw = json.loads((HERE / f"{name}.json").read_text())["signedProfiles"]
        support = {tuple(sorted((int(k), n) for k, n in profile.items())) for profile in raw}
        if profiles != support or counts != expected_counts:
            raise ValueError(f"Unexpected retained profiles in {name}")
        print(name, dict(counts), flush=True)


if __name__ == "__main__":
    warnings.filterwarnings("ignore", message="Unrecognized options detected", category=OptimizeWarning)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shard", type=int)
    parser.add_argument("stride", type=int)
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--final", action="store_true")
    parser.add_argument("--cover", action="store_true", help="Replay both stages across all shards")
    args = parser.parse_args()
    if not 0 <= args.shard < args.stride:
        parser.error("require 0 <= shard < stride")
    if args.replay and args.resume:
        parser.error("choose --replay or --resume")
    if args.cover:
        if args.shard or args.final or args.resume or args.replay:
            parser.error("run the two-stage cover with shard zero and no other modes")
        replay_cover(args.stride)
    else:
        run(args.shard, args.stride, args.replay, args.final, args.resume)
