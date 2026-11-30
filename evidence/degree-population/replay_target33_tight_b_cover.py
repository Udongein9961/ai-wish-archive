"""Regenerate the balanced-root projection and check one proof per completed signing."""

import argparse
import gzip
import json
from pathlib import Path

from target33_tight_b_cert import SAIL, case


HERE = Path(__file__).resolve().parent
VARIANTS = (
    (False, False, False, False),
    (True, False, False, False),
    (True, True, False, False),
    (True, True, False, True),
    (True, True, True, False),
)


def proof_path(archive, sign):
    for strong, pairs, exterior, geometry in VARIANTS:
        flags = ((strong, "strong"), (pairs, "pairs"), (exterior, "exterior"), (geometry, "geometry"))
        stem = str(sign) + "".join(f"-{name}" for enabled, name in flags if enabled)
        file = archive / f"{stem}.json.gz"
        if file.is_file():
            journal = archive / f"{stem}.jsonl" if exterior or geometry else None
            return file, strong, pairs, journal, geometry
    return None


def run(archives, shard, stride, partial, receipt):
    caps = json.loads((SAIL / "neighborhood-zero-blocks.json").read_text())["8"]
    signs = sorted((int(key), value) for key, value in caps.items() if value >= 11)
    if len(signs) != 24:
        raise ValueError("The signing cover changed")
    cases = [(sign, cap, checked_path(archives, sign)) for sign, cap in signs[shard::stride]]
    missing = [sign for sign, _, location in cases if location is None]
    if missing and not partial:
        raise ValueError(f"Missing sign proofs {missing}")
    checks = {}
    for sign, cap, location in cases:
        if location is None:
            continue
        path, strong, pairs, journal, geometry = location
        proof = json.loads(gzip.decompress(path.read_bytes()))
        status, checked = case(sign, cap, proof, 0, 0, strong, pairs, journal, geometry)
        if status not in ("static", "RUP") or checked != proof:
            raise ValueError(f"Sign {sign} did not replay")
        checks[sign] = {
            "file": f"{path.parent.name}/{path.name}",
            "status": status,
            "RUP": len(proof.get("proof", ())),
            "geometryExclusions": len(proof.get("geometry", ())),
        }
        print(sign, checks[sign], flush=True)
    result = {"shard": shard, "stride": stride, "checked": checks, "missing": missing}
    if receipt is not None:
        receipt.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    print("checked", len(checks), "of", len(cases), "signs", flush=True)
    return result


def checked_path(archives, sign):
    for archive in archives:
        location = proof_path(archive, sign)
        if location is not None:
            return location
    return None


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, action="append")
    parser.add_argument("--slice", nargs=2, type=int, default=(0, 1))
    parser.add_argument("--partial", action="store_true")
    parser.add_argument("--receipt", type=Path)
    args = parser.parse_args()
    shard, stride = args.slice
    if not 0 <= shard < stride:
        parser.error("require 0 <= shard < stride")
    archives = args.archive or [HERE / "target33-tight-b-proofs", HERE / "target33-tight-b-extended-proofs"]
    run(archives, shard, stride, args.partial, args.receipt)
