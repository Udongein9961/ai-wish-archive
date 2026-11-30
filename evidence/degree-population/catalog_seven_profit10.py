"""Enumerate seven-pair sides of profit >= 10 without any ambient degree tables."""

import argparse
from collections import Counter, defaultdict
import gzip
from itertools import combinations
import json
from pathlib import Path

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver

from check_rup import check
from seven_pair_catalog import EDGES, MATES, POINTS, actions, orbit, pair, template_edges, templates


HERE = Path(__file__).resolve().parent


def formula(edges):
    deleted = {e: i + 1 for i, e in enumerate(edges)}
    fixed_blue = set(EDGES) - set(edges) - MATES
    pool = IDPool(start_from=len(edges) + 1)
    clauses, chosen = [], {}
    through = defaultdict(list)
    for block in combinations(POINTS, 3):
        pairs = list(combinations(block, 2))
        if any(e in MATES for e in pairs):
            continue
        observers = [[pair(w, v) for v in block] for w in POINTS if w not in block]
        if any(all(e in fixed_blue for e in row) for row in observers):
            continue
        lit = pool.id()
        chosen[block] = lit
        for e in pairs:
            through[e].append(lit)
            if e in deleted:
                clauses.append([-lit, deleted[e]])
        for row in observers:
            if not any(e in MATES for e in row):
                clauses.append([-lit, *(-deleted[e] for e in row if e in deleted)])

    def at_most(literals, bound):
        if bound < 0:
            clauses.append([])
        elif bound < len(literals):
            clauses.extend(CardEnc.atmost(literals, bound, vpool=pool, encoding=EncType.seqcounter).clauses)

    for options in through.values():
        at_most(options, 1)
    # Each internal block uses three of the 42+d blue pairs, so
    # U>=10+d implies d<=6. The cardinality inequality is U-d>=10.
    at_most(list(deleted.values()), 6)
    at_most(list(chosen.values()), 16)
    at_most([*deleted.values(), *(-v for v in chosen.values())], len(chosen) - 10)
    return clauses, chosen


def block_word(word):
    return [-(i + 1) if word >> i & 1 else i + 1 for i in range(42)]


def check_packing(edges, word, packing):
    red = MATES | {e for i, e in enumerate(edges) if not word >> i & 1}
    used = set()
    if not 10 + word.bit_count() <= len(packing) <= 16:
        raise ValueError("The witness does not have the required profit")
    for t in packing:
        if len(t) != 3 or tuple(sorted(set(t))) != tuple(t) or any(x not in POINTS for x in t):
            raise ValueError("Invalid block")
        current = set(combinations(t, 2))
        if current & (red | used):
            raise ValueError("Repeated or red pair in a blue packing")
        if not all(any(pair(v, x) in red for x in t) for v in POINTS if v not in t):
            raise ValueError("A blue block has a blue observer")
        used.update(current)


def run(mask, replay):
    path = HERE / f"seven-profit10-unrestricted-{mask}.json.gz"
    edges = template_edges(mask)
    clauses, chosen = formula(edges)
    maps = tuple(actions(mask, edges))
    if replay:
        with gzip.open(path, "rt", encoding="ascii") as inp:
            cases, trace = json.load(inp)
    else:
        cases = []
        with Solver(name="glucose4", bootstrap_with=clauses) as solver:
            while solver.solve():
                model = {lit for lit in solver.get_model() if lit > 0}
                word = sum(1 << i for i in range(42) if i + 1 in model)
                group = orbit(word, maps)
                cases.append([word, [t for t, lit in chosen.items() if lit in model]])
                solver.append_formula(block_word(w) for w in sorted(group))
    covered = set()
    for word, packing in cases:
        group = orbit(word, maps)
        if not group or covered & group:
            raise ValueError("Invalid or repeated deletion orbit")
        check_packing(edges, word, packing)
        covered.update(group)
    clauses.extend(block_word(word) for word in sorted(covered))
    if not replay:
        with Solver(name="glucose4", bootstrap_with=clauses, with_proof=True) as solver:
            if solver.solve():
                raise ValueError("A deletion orbit escaped enumeration")
            trace = [line for line in solver.get_proof() if not line.startswith("d ")]
        if not trace or trace[-1] != "0":
            trace.append("0")
    check(clauses, trace)
    if not replay:
        path.write_bytes(gzip.compress(json.dumps([cases, trace], separators=(",", ":")).encode("ascii"), mtime=0))
    print(mask, len(cases), len(covered), dict(sorted(Counter(w.bit_count() for w, _ in cases).items())),
          len(trace), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sign", type=int)
    parser.add_argument("--shard", type=int, default=0)
    parser.add_argument("--stride", type=int, default=1)
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    signs = list(templates())
    if len(signs) != 54 or sum(size for _, size in signs) != 32768:
        raise ValueError("Incomplete template coverage")
    if args.sign is not None and args.sign not in {m for m, _ in signs}:
        parser.error("sign is not a canonical representative")
    for mask, _ in signs[args.shard::args.stride]:
        if args.sign is None or mask == args.sign:
            run(mask, args.replay)
