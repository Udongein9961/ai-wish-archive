"""Independent labeled-subset audit of the high-sum six-clique signature catalogs."""
import argparse
import json
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path


@lru_cache(None)
def matchable(row, bit):
    if not row:
        return True
    return any(row[0] & other == bit and matchable(row[1:i] + row[i+1:], bit)
               for i, other in enumerate(row) if i)


def extend(old, rows):
    width = len(rows)
    new = 1 << (width - 1)
    choose = 2 * (rows[-1] - 5)
    choices = list(combinations(range(12), choose))
    caps = [((sum(1 << j for j in q) | new),
             min(rows[-1], *(rows[j] for j in q)) - 5 if len(q) == 1 else 4 - len(q))
            for size in range(1, min(5, width))
            for q in combinations(range(width - 1), size)]
    transforms = [tuple(sum(((m >> old_index) & 1) << new_index
                            for new_index, old_index in enumerate(p)) for m in range(1 << width))
                  for p in permutations(range(width)) if tuple(rows[j] for j in p) == rows]
    result = set()
    for prior in old:
        # Individually label every one of the 12 columns before choosing the
        # new red neighbors. This differs from splitting multiplicity counts.
        seen = set()
        for subset in choices:
            trial = list(prior)
            for i in subset:
                trial[i] |= new
            trial = tuple(sorted(trial))
            if trial in seen:
                continue
            seen.add(trial)
            if any(sum(m & subset == subset for m in trial) > cap for subset, cap in caps):
                continue
            if not all(matchable(tuple(m for m in trial if m & bit), bit)
                       for bit in (1 << j for j in range(width))):
                continue
            result.add(min(tuple(sorted(t[m] for m in trial)) for t in transforms))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables", type=Path, nargs="+")
    a = parser.parse_args()
    common = {(0,) * 12}
    for width in range(1, 6):
        common = extend(common, (8,) * width)
        print(width, len(common), flush=True)
    for path in a.tables:
        table = json.loads(path.read_text())
        assert not table.get("fourSignatureFilter", False)
        expected = set(map(tuple, table["signatures"]))
        result = extend(common, tuple(table["rootDegrees"]))
        assert expected == result
        print(path.name, len(result), "all signature multisets agree", flush=True)
