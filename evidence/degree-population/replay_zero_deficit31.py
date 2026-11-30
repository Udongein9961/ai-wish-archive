"""Regenerate and replay the order-31 native seven-pair positive-deficit cover."""

import argparse
from collections import Counter
import gzip
import json

from check_rup import check
from rebuild_seven_profit33_from140 import HERE, blue_packing_cap
from recover_zero_deficit31 import MASS, exact_margin
from retry_perfect_seven31 import formula, replay_mates, replay_six_mates
from selected_extension import model
from seven_pair_catalog import MATES, template_edges, templates


DIRECT = {110, 1880}
MATE_SPLIT = {693, 1749, 1881}
SIX_MATES = {691}
LEGACY_INTEGER = {102, 684}


def scope():
    signs = list(templates())
    if len(signs) != 54 or sum(multiplicity for _, multiplicity in signs) != 32768:
        raise ValueError("Unexpected seven-pair signing cover")
    caps = {}
    pending = {}
    for sign, _ in signs:
        edges = MATES | set(template_edges(sign))
        adjacency = [0] * 14
        for a, b in edges:
            adjacency[a] |= 1 << b
            adjacency[b] |= 1 << a
        cap = blue_packing_cap(adjacency)
        caps[str(sign)] = cap
        if cap >= 5:
            pending[sign] = (edges, cap)
    frozen = json.loads((HERE / "zero-pack.json").read_text())["7"]
    if caps != frozen or len(pending) != 23:
        raise ValueError("Unexpected complete-side packing capacities")
    return pending


def integer_margin(sign, edges, cap):
    name = f"perfect-seven-31-w7-sign-{sign}.json" if sign in LEGACY_INTEGER else f"zero-deficit31-ray-{sign}.json"
    book = json.loads((HERE / name).read_text())
    m = model(31, edges, (), 0, packing_range=(5, cap), codegree_cap=7)
    margin = exact_margin(m, book, MASS)
    if type(margin) is not int or margin >= 0:
        raise ValueError(f"Failed integer separator for sign {sign}")
    print(sign, "integer separation", margin, flush=True)


def replay(sign, edges, cap):
    if sign in DIRECT:
        clauses, error = formula(sign)
        if error is not None:
            raise ValueError(f"Unexpected propagation result for direct sign {sign}")
        with gzip.open(HERE / f"perfect-seven31-retry-{sign}.json.gz", "rt", encoding="ascii") as src:
            proof = json.load(src)
        check(clauses, proof)
        print(sign, "checked RUP additions", len(proof), flush=True)
        return "direct RUP"
    if sign in MATE_SPLIT:
        replay_mates(sign)
        return "mate split"
    if sign in SIX_MATES:
        replay_six_mates(sign, 0, 1)
        return "six-mate split"
    integer_margin(sign, edges, cap)
    return "integer"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scope-only", action="store_true")
    parser.add_argument("--signs", type=int, nargs="+")
    parser.add_argument("--slice", nargs=2, type=int, default=(0, 1))
    args = parser.parse_args()
    shard, stride = args.slice
    if not 0 <= shard < stride:
        parser.error("require 0 <= shard < stride")
    pending = scope()
    print("54 signs, 31 with at most four eligible blue blocks, 23 terminal signs", flush=True)
    chosen = sorted(pending)[shard::stride]
    if args.signs is not None:
        if len(set(args.signs)) != len(args.signs) or not set(args.signs) <= set(chosen):
            parser.error("requested sign outside this shard or repeated")
        chosen = args.signs
    if args.scope_only:
        print([(s, pending[s][1]) for s in chosen])
    else:
        totals = Counter(replay(sign, *pending[sign]) for sign in chosen)
        print(sum(totals.values()), "terminal signs checked", dict(totals), flush=True)
