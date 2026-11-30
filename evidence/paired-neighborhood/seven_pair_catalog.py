"""Verify exhaustiveness of the local seventeen-block catalog on fourteen paired leaves."""

import argparse
from array import array
from collections import defaultdict
import gzip
from itertools import combinations, permutations, product
import json
from pathlib import Path
from threading import Timer

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver

from check_rup import check

HERE = Path(__file__).resolve().parent
POINTS = range(14)
PAIR_LABELS = range(7)
SIGN_BITS = {e: 1 << i for i, e in enumerate(combinations(range(1, 7), 2))}
EDGES = tuple(combinations(POINTS, 2))
MATES = {(2 * i, 2 * i + 1) for i in PAIR_LABELS}


def pair(x, y):
    return (x, y) if x < y else (y, x)


def sign(mask, i, j):
    return int(bool(mask & SIGN_BITS.get(pair(i, j), 0)))


def templates():
    """Normalize the first pair to sign zero, then take the orbits of the pair permutations."""
    transforms = []
    for i in range(6):
        p = list(PAIR_LABELS)
        p[i:i + 2] = [p[i + 1], p[i]]

        def transform(mask):
            return sum(bit for (a, b), bit in SIGN_BITS.items()
                       if sign(mask, p[a], p[b]) ^ sign(mask, p[0], p[a]) ^ sign(mask, p[0], p[b]))

        transforms.append([[transform(value << shift) for value in range(32)] for shift in (0, 5, 10)])
    seen = bytearray(1 << 15)
    for mask in range(len(seen)):
        if seen[mask]:
            continue
        queue = array("I", [mask])
        seen[mask] = 1
        for value in queue:
            for a, b, c in transforms:
                other = a[value & 31] ^ b[(value >> 5) & 31] ^ c[value >> 10]
                if not seen[other]:
                    seen[other] = 1
                    queue.append(other)
        yield mask, len(queue)


def template_edges(mask):
    return [e for e in EDGES if e not in MATES and (e[0] ^ e[1]) & 1 == sign(mask, e[0] // 2, e[1] // 2)]


def actions(mask, edges):
    """List the induced actions of all pair-preserving automorphisms of the template."""
    edge_index = {e: i for i, e in enumerate(edges)}
    for order in permutations(PAIR_LABELS):
        flip = [sign(mask, order[0], order[i]) for i in PAIR_LABELS]
        if any(sign(mask, i, j) ^ flip[i] ^ flip[j] != sign(mask, order[i], order[j])
               for i, j in combinations(PAIR_LABELS, 2)):
            continue
        for global_flip in (0, 1):
            vertices = [2 * order[i // 2] + ((i & 1) ^ flip[i // 2] ^ global_flip) for i in POINTS]
            yield tuple(edge_index[pair(vertices[x], vertices[y])] for x, y in edges)


def orbit(word, permutations_of_edges):
    present = [i for i in range(42) if word >> i & 1]
    return {sum(1 << perm[i] for i in present) for perm in permutations_of_edges}


def formula(edges):
    deleted = {e: i + 1 for i, e in enumerate(edges)}
    fixed_blue = set(EDGES) - set(edges) - MATES
    next_id = IDPool(start_from=1 + len(edges))
    clauses, chosen = [], {}
    through = defaultdict(list)
    for block in combinations(POINTS, 3):
        pairs = tuple(combinations(block, 2))
        if any(e in MATES for e in pairs):
            continue
        view = [[pair(w, v) for v in block] for w in POINTS if w not in block]
        if any(all(e in fixed_blue for e in es) for es in view):
            continue
        lit = next_id.id()
        chosen[block] = lit
        for e in pairs:
            through[e].append(lit)
            if e in deleted:
                clauses.append([-lit, deleted[e]])
        for es in view:
            if not any(e in MATES for e in es):
                clauses.append([-lit, *(-deleted[e] for e in es if e in deleted)])

    def at_most(lits, bound, guard=()):
        if bound < 0:
            clauses.append(list(guard))
        elif bound < len(lits):
            new = CardEnc.atmost(lits, bound=bound, vpool=next_id, encoding=EncType.seqcounter)
            clauses.extend([*guard, *clause] for clause in new.clauses)

    for incident in through.values():
        at_most(incident, 1)
    at_most(list(chosen.values()), 17)
    at_most([-v for v in chosen.values()], len(chosen) - 17)
    for x in POINTS:
        incident = [v for t, v in chosen.items() if x in t]
        removed = [v for e, v in deleted.items() if x in e]
        at_most(incident, 4)
        at_most(removed, 3)
        full_degree = next_id.id()
        # Four blocks require eight blue edges, at least two of them deleted red edges.
        at_most(incident, 3, (full_degree,))
        at_most([-v for v in removed], len(removed) - 2, (-full_degree,))
    return clauses


def exact_packing(edges, word):
    red = MATES | {e for i, e in enumerate(edges) if not word >> i & 1}
    candidates = []
    for t in combinations(POINTS, 3):
        pairs = set(combinations(t, 2))
        if pairs & red:
            continue
        if all(any(pair(v, x) in red for x in t) for v in POINTS if v not in t):
            candidates.append((t, pairs))

    def search(available, taken):
        need = 17 - len(taken)
        if not need:
            yield taken
        else:
            for i in range(len(available) - need + 1):
                t, used = available[i]
                suffix = [(u, es) for u, es in available[i + 1:] if es.isdisjoint(used)]
                yield from search(suffix, (*taken, t))

    return red, list(search(candidates, ()))


def six_clique_test(red, packing):
    def clique(points):
        return all(e in red for e in combinations(sorted(points), 2))

    if any(clique(points) for points in combinations(POINTS, 5)):
        return 0
    tested = 0
    for trans in product((0, 1, 2), repeat=7):
        picked = {2 * i + q for i, q in enumerate(trans) if q != 2}
        if all(picked.intersection(t) for t in packing):
            tested += 1
            if not any(clique(q) for q in combinations(sorted(picked), 4)):
                raise ValueError("An extra-leaf signature escaped the red six-clique test")
    return tested


def named_catalog():
    data = json.loads((HERE / "seven-pair-catalog.json").read_text(encoding="utf-8"))
    graphs = {(m, word): multiplicity for m, word, multiplicity, _, _ in data["graphs"]}
    result = defaultdict(list)
    for mask, word, packing, count in data["packs"]:
        if count != 1 or (mask, word) not in graphs:
            raise ValueError("Inconsistent catalog")
        result[mask].append((word, tuple(map(tuple, packing)), graphs.pop((mask, word))))
    if graphs:
        raise ValueError("A catalog graph lacks a packing")
    return result


def obtain_proof(clauses, timeout):
    with Solver(name="glucose4", bootstrap_with=clauses, with_proof=True) as solver:
        timer = Timer(timeout, solver.interrupt)
        timer.start()
        try:
            outcome = solver.solve_limited(expect_interrupt=True)
        finally:
            timer.cancel()
            timer.join()
        if outcome is not False:
            raise ValueError(f"Certificate generation returned {outcome}")
        proof = []
        for line in solver.get_proof():
            if not line.startswith("d "):
                proof.append(line)
            if line.strip() == "0":
                break
        if not proof or proof[-1].strip() != "0":
            proof.append("0")
        return proof


def verify(archive, generate, timeout, shard):
    catalog = named_catalog()
    signs = list(templates())
    if len(signs) != 54 or sum(size for _, size in signs) != 32768:
        raise ValueError("The normalized sign partition is incomplete")
    if not set(catalog).issubset(mask for mask, _ in signs):
        raise ValueError("Catalog contains a noncanonical sign")
    entries = 0
    for index, (mask, _) in enumerate(signs):
        if index % shard[1] != shard[0]:
            continue
        edges = template_edges(mask)
        clauses = formula(edges)
        seen, hits = set(), 0
        maps = tuple(actions(mask, edges)) if mask in catalog else ()
        for word, given, expected_size in catalog.get(mask, ()):
            group = orbit(word, maps)
            if not group or min(group) != word or len(group) != expected_size or group & seen:
                raise ValueError(f"Invalid graph orbit for sign {mask}")
            seen.update(group)
            red, possible = exact_packing(edges, word)
            if possible != [given]:
                raise ValueError(f"Packing is not unique for sign {mask} and word {word}")
            hits += six_clique_test(red, given)
            entries += 1
        for word in sorted(seen):
            clauses.append([-i - 1 if word >> i & 1 else i + 1 for i in range(len(edges))])
        path = archive / f"sign-{mask}.json.gz"
        if path.is_file():
            with gzip.open(path, "rt", encoding="utf-8") as stream:
                proof = json.load(stream)
        elif generate:
            proof = obtain_proof(clauses, timeout)
        else:
            raise FileNotFoundError(path)
        check(clauses, proof)
        if generate and not path.is_file():
            with gzip.open(path, "wt", encoding="utf-8") as stream:
                json.dump(proof, stream, separators=(",", ":"))
        print(f"sign {mask}: {len(seen)} covered graphs, {hits} extra-leaf signatures, {len(proof)} RUP additions", flush=True)
    if shard == (0, 1):
        if entries != 24:
            raise ValueError("Wrong number of equality cases")
        print("Verified 54 signs, 24 equality diagrams, and the red six-clique obstruction.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=HERE / "seven-pair-catalog-proofs")
    parser.add_argument("--generate", action="store_true")
    parser.add_argument("--timeout", type=float, default=120)
    parser.add_argument("--shard", nargs=2, type=int, default=(0, 1))
    options = parser.parse_args()
    if options.generate:
        options.archive.mkdir(parents=True, exist_ok=True)
    verify(options.archive, options.generate, options.timeout, tuple(options.shard))
