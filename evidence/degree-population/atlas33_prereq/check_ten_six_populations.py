"""Check the population implication used for a degree-ten universal vertex."""

import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[2] / "sail"
DEGREES = tuple(map(str, range(6, 11)))


def check(path, count):
    table = json.loads(path.read_text(encoding="ascii"))
    rows = table["signedProfiles"]
    if table["order"] != 33 or len(rows) != count:
        raise ValueError(f"Unexpected population count in {path}")
    profiles = set()
    for row in rows:
        if not set(row) <= set(DEGREES) or any(type(n) is not int or n < 0 for n in row.values()):
            raise ValueError(f"Invalid population row in {path}")
        profile = tuple(row.get(d, 0) for d in DEGREES)
        if sum(profile) != 33 or profile in profiles:
            raise ValueError(f"Invalid or repeated population row in {path}")
        profiles.add(profile)
    oriented = profiles | {row[::-1] for row in profiles}
    pairs = sorted({(row[0], row[-1]) for row in oriented if row[-1]})
    if pairs != [(0, 1), (0, 2), (0, 3), (0, 4), (1, 1)]:
        raise ValueError(f"The required degree implication changed in {path}")
    print(path.name, "signed", len(profiles), "oriented", len(oriented), "pairs", pairs)


if __name__ == "__main__":
    check(HERE.parent / "33-published-local-caps.json", 140)
    check(SAIL / "neighbor-types-33.json", 285)
