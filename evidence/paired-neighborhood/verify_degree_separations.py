"""Check the signed integer inequalities in the supplied degree-model projections."""

import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def verify(case):
    columns = case["columns"]
    mass = case["mass_bound"]
    if type(columns) is not int or type(mass) is not int or columns <= 0 or mass <= 0:
        raise ValueError("Invalid column count or mass bound")
    scores = [0] * columns
    target = 0
    for kind, weight, rhs, entries in case["rows"]:
        if kind not in ("eq", "upper") or type(weight) is not int or type(rhs) is not int:
            raise ValueError("Malformed weighted row")
        if kind == "upper" and weight > 0 or not weight:
            raise ValueError("Invalid weight for this row")
        target += weight * rhs
        prior = -1
        for column, coefficient in entries:
            if type(column) is not int or type(coefficient) is not int or not prior < column < columns:
                raise ValueError("Invalid or unordered sparse column entry")
            scores[column] += weight * coefficient
            prior = column
    maximum = max(0, max(scores))
    margin = target - mass * maximum
    if margin <= 0 or [target, maximum, margin] != case["expected"]:
        raise ValueError(f"Strict separation failed for {case['population']}")
    return target, maximum, margin


def main():
    with gzip.open(HERE / "degree-model-projections.json.gz", "rt", encoding="utf-8") as source:
        cases = json.load(source)
    identities = {(case["kind"], tuple(case["population"])) for case in cases}
    if len(cases) != 11 or len(identities) != 11:
        raise ValueError("Expected eleven distinct certificate instances")
    for case in cases:
        target, maximum, margin = verify(case)
        print(f"{case['kind']} {case['population']}: {len(case['rows'])} weighted rows, "
              f"{case['columns']} columns, target {target}, max {maximum}, margin {margin}")
    print("Verified 11 strict separations for the supplied models.")


if __name__ == "__main__":
    main()
