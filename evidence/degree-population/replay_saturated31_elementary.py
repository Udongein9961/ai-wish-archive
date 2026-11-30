"""Replay exact exterior-incidence separators for all 40 saturated eight-side graphs."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
from runpy import run_path


HERE = Path(__file__).resolve().parent
STEM = "31-saturated14-elementary"
MODEL_PATH = HERE.parents[1] / "sail/seven-exterior-master31.py"


def integer_certificate(cert):
    payload = cert.read_bytes()
    data = json.loads(payload)
    if isinstance(data, dict) and "opposedBounds" in data:
        if data.keys() != {"opposedBounds"} or type(data["opposedBounds"]) is not int:
            raise ValueError("Invalid incompatible-bounds certificate")
    else:
        weights = data
        if isinstance(data, dict):
            if data.keys() != {"weights", "cap"} or type(data["cap"]) is not int or data["cap"] != 465:
                raise ValueError("Invalid bounded integer certificate")
            weights = data["weights"]
        if not weights or any(len(row) != 2 or any(type(v) is not int for v in row) or row[0] < 0 or not row[1]
                              for row in weights):
            raise ValueError("Invalid integer weights")
        if len({i for i, _ in weights}) != len(weights):
            raise ValueError("Duplicate certificate row")
    return sha256(payload).hexdigest()


def replay_packing(catalog, index, archive):
    tree = archive / f"g{index}/tree.json"
    payload = tree.read_bytes()
    files = {tree.relative_to(HERE).as_posix(): sha256(payload).hexdigest()}
    for label, record in json.loads(payload).items():
        if not re.fullmatch(r"h[1-2][0-9][01]*", label):
            raise ValueError("Invalid packing cover label")
        if record.get("excluded"):
            cert = tree.with_name(f"{label}.json")
            files[cert.relative_to(HERE).as_posix()] = integer_certificate(cert)
    check = run_path(str(MODEL_PATH.with_name("packing-family-exterior.py")))["run"]
    result = check(catalog, index, 31, archive, True, 2, clique_cuts=True)
    if not result["closed"]:
        raise ValueError((index, "Incomplete packing-family cover"))
    return files, result


def replay(partial, resume, legacy=False):
    if not __debug__:
        raise RuntimeError("Run the exterior model with Python assertions enabled")
    scope = "all" if legacy else "corrected"
    payload = (HERE / f"{STEM}-{scope}-catalog.json").read_bytes()
    catalog = json.loads(payload)
    model = run_path(str(MODEL_PATH))["model"]
    if len(catalog["graphs"]) != 40:
        raise ValueError("Wrong saturated-side graph cover")
    output = HERE / f"{STEM}-{scope}-proof-cover.json"
    catalog_hash = sha256(payload).hexdigest()
    old = json.loads(output.read_text()) if resume and output.is_file() else {}
    model_hash = sha256(MODEL_PATH.read_bytes()).hexdigest()
    if old and (old["catalogSHA256"], old["modelSHA256"]) != (catalog_hash, model_hash):
        raise ValueError("The resumed graph cover or model changed")
    results = old.get("checked", {})
    sources = [("projected", True), ("dual", True)] if legacy else [("corrected", True), ("lifted", True), ("cutting", True), ("cutting", False)]
    packing_archive = HERE / f"{STEM}-corrected-packing-proofs"
    packing_status = HERE / f"{STEM}-corrected-packing.json"
    packing = json.loads(packing_status.read_text()) if not legacy and packing_status.is_file() else {}
    for i, (_, _, adj, allowed, supports) in enumerate(catalog["graphs"]):
        key = str(i)
        if key in results:
            case = results[key]
            if any(sha256((HERE / name).read_bytes()).hexdigest() != digest for name, digest in case["files"].items()):
                raise ValueError((i, "The resumed exact certificate changed"))
            continue
        for source, clique in sources:
            suffix = "" if clique else "-no-clique"
            cert = HERE / f"{STEM}-{source}-proofs" / f"g{i}{suffix}.json"
            if cert.is_file():
                break
        else:
            if not packing.get(key, {}).get("closed"):
                continue
            files, answer = replay_packing(catalog, i, packing_archive)
            source = "packing"
        if source != "packing":
            digest = integer_certificate(cert)
            rows = [catalog["rows"][j] for j in supports]
            answer = model(adj, allowed, rows, advanced=True, clique_cuts=clique, replay=True, certificate=cert)
            if answer["rhs"] >= 0 or sha256(cert.read_bytes()).hexdigest() != digest:
                raise ValueError((i, "Invalid or changing certificate"))
            files = {cert.relative_to(HERE).as_posix(): digest}
        results[key] = {"source": source, "files": files, **answer}
        receipt = {"catalogSHA256": catalog_hash, "modelSHA256": model_hash, "checked": results}
        temp = output.with_suffix(".tmp")
        temp.write_text(json.dumps(receipt, separators=(",", ":")) + "\n")
        temp.replace(output)
        print(i, answer, flush=True)
    missing = sorted(set(range(40)) - set(map(int, results)))
    print(len(results), "of 40 exact replays. Missing", missing, flush=True)
    if missing and not partial:
        raise ValueError("The saturated-side proof cover is incomplete")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--partial", action="store_true")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--legacy", action="store_true", help="only check the historical row subset")
    args = parser.parse_args()
    replay(args.partial, args.resume, args.legacy)
