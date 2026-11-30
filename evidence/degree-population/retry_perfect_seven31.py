"""Full-host refutations for the remaining zero-deficit seven-pair signs."""

import argparse
import gzip
import json
from itertools import combinations, permutations
from pathlib import Path
import runpy
from threading import Timer

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver

from seven_pair_catalog import MATES, POINTS, pair, sign as pair_sign, template_edges


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[1] / "sail"


def formula(sign, packing=None, whole=True, mate_branch=None, order=31, deleted=0, minimum=5,
            paired_counts=False, leaf_degree=None, extra_block=None, second_center=False):
    host = runpy.run_path(str(SAIL / "core-extension-sat.py"))
    support = runpy.run_path(str(SAIL / "root-link-support.py"))["support"]
    lib = host["lib"]
    state = lib["State"](order)
    for x, y in sorted(MATES):
        state.block((0, x + 1, y + 1), 1)
    for x in range(15, order, 2):
        state.block((0, x, x + 1), 0)
    red = MATES | {e for i, e in enumerate(template_edges(sign)) if not deleted >> i & 1}
    for x, y in combinations(POINTS, 2):
        state.paint(x + 1, y + 1, int((x, y) in red))
    if packing is not None:
        for triangle in packing:
            state.block(tuple(v + 1 for v in triangle), 0)
    min_degree = (order - 1) // 2 - 10
    leaf_bits = sum(1 << x for x in range(1, 15))
    degree = [(7, 7)] + [
        (max(min_degree, (state.g[1][x] & leaf_bits).bit_count()), 10) for x in range(1, 15)
    ] + [(min_degree, 10)] * (order - 15)
    if leaf_degree is not None:
        if not mate_branch or len({a for a, _, _ in mate_branch}) != 1:
            raise ValueError("A degree split needs mates at one chosen leaf")
        leaf = 1 + mate_branch[0][0]
        if not degree[leaf][0] <= leaf_degree <= degree[leaf][1]:
            raise ValueError("The leaf degree is outside the original interval")
        degree[leaf] = (leaf_degree, leaf_degree)
    try:
        if mate_branch is not None:
            for a, b, exterior in mate_branch:
                state.block((a + 1, b + 1, exterior), 1)
        if extra_block is not None:
            state.block((leaf, *extra_block), 1)
        state.propagate(degree)
        support(state, degree, lib["Impossible"])
    except lib["Impossible"] as error:
        return None, str(error)
    clauses, _, triples = host["solve"](
        state, degree, "glucose4", 0, compile_only=True, maximum_codegree=7 if order == 31 else 8,
        clique_cuts=True, neighborhoods=True,
    )
    leaves = set(range(1, 15))
    fixed = sum(c == 0 and set(t) <= leaves for t, c in state.blocks.items())
    unresolved = [v for v, (t, c) in triples.items() if c == 0 and set(t) <= leaves]
    if packing is not None and whole:
        if len(packing) != fixed:
            clauses.append([])
        clauses.extend([-v] for v in unresolved)
    target = minimum - fixed
    if target > len(unresolved):
        clauses.append([])
    elif target > 0:
        next_var = max((abs(v) for c in clauses for v in c), default=0) + 1
        clauses.extend(CardEnc.atleast(unresolved, target, vpool=IDPool(start_from=next_var),
                                       encoding=EncType.seqcounter).clauses)
    if paired_counts:
        pool = IDPool(start_from=max(abs(v) for c in clauses for v in c) + 1)
        def internal_count(red, blue):
            sides = [(red, 0), (blue, 1)]
            terms = [[v for v, (t, c) in triples.items() if c == color and set(t) <= side]
                     for side, color in sides]
            known = [sum(c == color and set(t) <= side for t, c in state.blocks.items())
                     for side, color in sides]
            limits = {14: 16, 16: 23}
            # A block crossing the two sides covers exactly two crossing pairs.
            total = order * (order - 1) // 6 - (order - 1) // 2 - len(red) * len(blue) // 2
            required = total - sum(known)
            all_internal = terms[0] + terms[1]
            if not 0 <= required <= len(all_internal):
                clauses.append([])
            else:
                clauses.extend(CardEnc.equals(all_internal, required, vpool=pool,
                                              encoding=EncType.seqcounter).clauses)
            for variables, present, (side, _) in zip(terms, known, sides):
                budget = limits.get(len(side), present+len(variables)) - present
                if budget < 0:
                    clauses.append([])
                elif budget < len(variables):
                    clauses.extend(CardEnc.atmost(variables, budget, vpool=pool,
                                                  encoding=EncType.seqcounter).clauses)

        internal_count(leaves, set(range(15, order)))
        if second_center:
            red, blue = ({x for x in range(order) if state.g[c][leaf] >> x & 1} for c in (1, 0))
            if len(red) != 16 or len(blue) != 14:
                raise ValueError("The chosen leaf has an incompletely exposed neighborhood")
            internal_count(red, blue)
    return clauses, None


def spoke_branches(sign):
    red = MATES | set(template_edges(sign))
    candidates = [
        (v, others)
        for v in POINTS
        for others in combinations((u for u in POINTS if u // 2 != v // 2 and pair(u, v) in red), 3)
    ]
    v, neighbors = max(candidates, key=lambda r: sum(e in red for e in combinations(r[1], 2)))
    # The mate of each cross-spoke lies outside the red side. They are
    # distinct as the spokes meet. Up to relabeling the exterior pairs
    # through the center, either all three mates occupy different pairs
    # or exactly one of their three unordered pairs is a center pair.
    labels = [(15, 17, 19), (15, 16, 17), (15, 17, 16), (17, 15, 16)]
    return [tuple((v, u, label) for u, label in zip(neighbors, layout)) for layout in labels]


def fourth_spoke_branches(sign, layout):
    first = spoke_branches(sign)[layout]
    v = first[0][0]
    red = set(template_edges(sign))
    chosen = {u for _, u, _ in first}
    u = max((u for u in POINTS if u not in chosen and pair(v, u) in red),
            key=lambda u: sum(pair(u, w) in red for w in chosen))
    used = {x for _, _, x in first}
    # The fourth mate can use the unused end of an occupied pair, or a
    # fresh pair. All choices of fresh pair are equivalent by relabeling.
    open_ends = {15 + ((x - 15) ^ 1) for x in used} - used
    fresh = next(x for x in range(15, 31, 2) if x not in used and x + 1 not in used)
    return [(*first, (v, u, x)) for x in [*sorted(open_ends), fresh]]


def automorphisms(mask):
    red = MATES | set(template_edges(mask))
    for order in permutations(range(7)):
        flip = [pair_sign(mask, order[0], order[i]) for i in range(7)]
        if any(pair_sign(mask, i, j) ^ flip[i] ^ flip[j] != pair_sign(mask, order[i], order[j])
               for i, j in combinations(range(7), 2)):
            continue
        for offset in (0, 1):
            perm = [2 * order[i // 2] + ((i & 1) ^ flip[i // 2] ^ offset) for i in POINTS]
            if {pair(perm[x], perm[y]) for x, y in red} != red:
                raise ValueError("Incorrect graph symmetry")
            yield perm


def six_spoke_branches(mask):
    v = spoke_branches(mask)[0][0][0]
    red = set(template_edges(mask))
    neighbors = tuple(w for w in POINTS if pair(v, w) in red)
    if len(neighbors) != 6:
        raise ValueError("Expected six red cross-spokes")

    def partitions(points):
        if not points:
            yield ()
            return
        x, *tail = points
        for rest in partitions(tail):
            yield ((x,), *rest)
        for i, y in enumerate(tail):
            for rest in partitions(tail[:i] + tail[i+1:]):
                yield ((x, y), *rest)

    group = [p for p in automorphisms(mask) if p[v] == v]
    if not group:
        raise ValueError("Missing identity automorphism")
    all_cases = set(partitions(neighbors))
    if len(all_cases) != 76:
        raise ValueError("Incomplete six-spoke partition cover")
    branches = []
    while all_cases:
        case = min(all_cases)
        images = {tuple(sorted(tuple(sorted(p[w] for w in block)) for block in case)) for p in group}
        if not images <= all_cases:
            raise ValueError("Overlapping placement orbits")
        all_cases.difference_update(images)
        branches.append(tuple(
            (v, w, 15 + 2*i + j) for i, block in enumerate(case) for j, w in enumerate(block)
        ))
    return branches


def extra_eight_blocks(branch):
    # There are already seven red blocks at the leaf. An eighth uses two
    # unused exterior endpoints. Two endpoints of one blue center block
    # cannot be selected, as their pair is already covered.
    used = {w for _, _, w in branch}
    pairs = [(x, x+1) for x in range(15, 31, 2)]
    fixed = [v for pair in pairs if len(used.intersection(pair)) == 1 for v in pair if v not in used]
    fresh = [x for x, y in pairs if x not in used and y not in used]
    if len(used) != 6 or len(fresh) < 2:
        raise ValueError("Expected six fixed exterior mates")
    return [*combinations(fixed, 2), *((x, fresh[0]) for x in fixed), (fresh[0], fresh[1])]


def packing_orbits(mask, single=False):
    red = MATES | set(template_edges(mask))
    adj = [sum(1 << y for y in POINTS if x != y and pair(x, y) in red) for x in POINTS]
    pack = runpy.run_path(str(SAIL / "seven-perfect-host31.py"))["packings"]
    autos = list(automorphisms(mask))
    if single:
        all_packs = set(pack(adj, 1))
    else:
        all_packs = set(pack(adj, 5)) | set(pack(adj, 6))
        if mask != 1881 or len(all_packs) != 38 or list(pack(adj, 7)):
            raise ValueError("Unexpected packing catalog")
    alive = all_packs.copy()
    result = []
    while alive:
        chosen = min(alive)
        images = {tuple(sorted(tuple(sorted(perm[i] for i in triangle)) for triangle in chosen))
                  for perm in autos}
        if not images <= alive:
            raise ValueError("Overlapping or invalid packing orbit")
        alive.difference_update(images)
        result.append((chosen, len(images)))
    print("packing orbits", len(result), "sizes", [n for _, n in result], flush=True)
    return result


def run(sign, seconds, conflicts, packing_index=None, single=False, mate_layout=None,
        fourth=None, paired_counts=False, six=None, leaf_degree=None, extra=None,
        second_center=False):
    check = runpy.run_path(str(SAIL / "six-clique-proofbook.py"))["check"]
    if packing_index is None:
        label, packing = str(sign), None
    else:
        kind = "triple" if single else "packing"
        label = f"{sign}-{kind}-{packing_index}"
        packing = packing_orbits(sign, single)[packing_index][0]
    mate_branch = None
    if mate_layout is not None:
        label = f"{label}-mates-{mate_layout}"
        if fourth is None:
            mate_branch = spoke_branches(sign)[mate_layout]
        else:
            label = f"{label}-{fourth}"
            mate_branch = fourth_spoke_branches(sign, mate_layout)[fourth]
    if six is not None:
        label = f"{label}-six-{six}"
        mate_branch = six_spoke_branches(sign)[six]
    if leaf_degree is not None:
        label += f"-degree-{leaf_degree}"
    extra_block = None
    if extra is not None:
        label += f"-extra-{extra}"
        extra_block = extra_eight_blocks(mate_branch)[extra]
    if paired_counts:
        label += "-paired-counts"
    if second_center:
        label += "-second-center"
    clauses, error = formula(sign, packing, not single, mate_branch, paired_counts=paired_counts,
                             leaf_degree=leaf_degree, extra_block=extra_block, second_center=second_center)
    if error:
        dest = HERE / f"perfect-seven31-retry-{label}-propagation.json"
        dest.write_text(json.dumps({"propagation": error}) + "\n", encoding="ascii")
        print(sign, "propagation", error, flush=True)
        return
    with Solver(name="glucose4", bootstrap_with=clauses, with_proof=True) as solver:
        solver.conf_budget(conflicts)
        timer = Timer(seconds, solver.interrupt) if seconds else None
        if timer:
            timer.start()
        try:
            result = solver.solve_limited(expect_interrupt=bool(timer))
        finally:
            if timer:
                timer.cancel()
                timer.join()
                solver.clear_interrupt()
        if result is not False:
            print(sign, result, solver.accum_stats(), flush=True)
            return
        trace = [r for r in solver.get_proof() if not r.startswith("d ")]
    if not trace or trace[-1] != "0":
        trace.append("0")
    check(clauses, trace)
    path = HERE / f"perfect-seven31-retry-{label}.json.gz"
    path.write_bytes(gzip.compress(json.dumps(trace, separators=(",", ":")).encode("ascii"), mtime=0))
    print(sign, "RUP", len(trace), flush=True)


def replay_branch(sign, suffix, branch, leaf_degree=None, extra_block=None):
    check = runpy.run_path(str(SAIL / "six-clique-proofbook.py"))["check"]
    stem = HERE / f"perfect-seven31-retry-{sign}-{suffix}"
    modes = [(False, False, ""), (True, False, "-paired-counts")]
    if extra_block is not None:
        modes.append((True, True, "-paired-counts-second-center"))
    for paired_counts, second_center, mode in modes:
        name = stem.with_name(stem.name + mode)
        proof = name.with_suffix(".json.gz")
        receipt = name.with_name(name.name + "-propagation.json")
        if not proof.is_file() and not receipt.is_file():
            continue
        clauses, error = formula(sign, mate_branch=branch, paired_counts=paired_counts,
                                 leaf_degree=leaf_degree, extra_block=extra_block,
                                 second_center=second_center)
        if error is not None:
            if json.loads(receipt.read_text()) != {"propagation": error}:
                raise ValueError(("Propagation receipt changed", sign, suffix))
            return 0
        with gzip.open(proof, "rt", encoding="ascii") as stream:
            trace = json.load(stream)
        check(clauses, trace)
        return len(trace)
    return None


def replay_mates(sign):
    expected_pairs = [frozenset(), frozenset({(0, 1)}), frozenset({(0, 2)}), frozenset({(1, 2)})]
    additions = 0
    refutations = 0
    for index, branch in enumerate(spoke_branches(sign)):
        ext = [x for _, _, x in branch]
        if len(set(ext)) != 3 or frozenset((i, j) for i, j in combinations(range(3), 2)
                                           if (ext[i] - 15) // 2 == (ext[j] - 15) // 2) != expected_pairs[index]:
            raise ValueError("Incomplete unlabeled mate placement cover")
        count = replay_branch(sign, f"mates-{index}", branch)
        if count is not None:
            additions += count
            refutations += 1
        else:
            for i, refinement in enumerate(fourth_spoke_branches(sign, index)):
                count = replay_branch(sign, f"mates-{index}-{i}", refinement)
                if count is None:
                    raise FileNotFoundError(f"Missing checked mate case {sign}/{index}/{i}")
                additions += count
                refutations += 1
    print(sign, 4, "mate layouts", refutations, "terminal checks", additions, "checked additions", flush=True)


def replay_six_mates(sign, shard, stride):
    branches = six_spoke_branches(sign)
    indices = range(shard, len(branches), stride)
    certified = 0
    missing = []
    for i in indices:
        branch = branches[i]
        count = replay_branch(sign, f"six-{i}", branch)
        if count is None:
            pieces = [replay_branch(sign, f"six-{i}-degree-{d}", branch, d) for d in range(7, 11)]
            if pieces[1] is None and all(pieces[k] is not None for k in (0, 2, 3)):
                extra = [replay_branch(sign, f"six-{i}-degree-8-extra-{k}", branch, 8, block)
                         for k, block in enumerate(extra_eight_blocks(branch))]
                if None not in extra:
                    pieces[1] = sum(extra)
            if None in pieces:
                missing.append(i)
                continue
            count = sum(pieces)
        print(sign, i, count, "checked additions", flush=True)
        certified += 1
    print(sign, shard, certified, "of", len(indices), "layouts checked. Missing", missing, flush=True)
    if missing:
        raise SystemExit(1)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("sign", type=int)
    p.add_argument("--seconds", type=float, default=30)
    p.add_argument("--conflicts", type=int, default=80000)
    p.add_argument("--packings", action="store_true")
    p.add_argument("--packing-index", type=int)
    p.add_argument("--single", action="store_true")
    p.add_argument("--mate-layout", type=int, choices=range(4))
    p.add_argument("--fourth-mate", type=int, choices=range(4))
    p.add_argument("--paired-counts", action="store_true")
    p.add_argument("--six-mates", type=int)
    p.add_argument("--leaf-degree", type=int, choices=range(7, 11))
    p.add_argument("--extra-block", type=int)
    p.add_argument("--second-center-counts", action="store_true")
    p.add_argument("--count-six-mates", action="store_true")
    p.add_argument("--replay-mates", action="store_true")
    p.add_argument("--replay-six-mates", action="store_true")
    p.add_argument("--replay-slice", type=int, nargs=2, default=(0, 1))
    a = p.parse_args()
    if a.packings:
        packing_orbits(a.sign, a.single)
    elif a.count_six_mates:
        print(a.sign, len(six_spoke_branches(a.sign)), "six-mate layouts")
    elif a.replay_mates:
        replay_mates(a.sign)
    elif a.replay_six_mates:
        shard, stride = a.replay_slice
        if not 0 <= shard < stride:
            p.error("replay slice must have a valid residue and stride")
        replay_six_mates(a.sign, shard, stride)
    else:
        if a.fourth_mate is not None and (a.mate_layout is None or
                a.fourth_mate >= len(fourth_spoke_branches(a.sign, a.mate_layout))):
            p.error("fourth mate index outside this layout")
        if a.six_mates is not None and (a.mate_layout is not None or a.packing_index is not None or
                not 0 <= a.six_mates < len(six_spoke_branches(a.sign))):
            p.error("six-mate index requires a valid standalone layout")
        if a.leaf_degree is not None and a.six_mates is None:
            p.error("--leaf-degree requires --six-mates")
        if a.extra_block is not None and (a.leaf_degree != 8 or not
                0 <= a.extra_block < len(extra_eight_blocks(six_spoke_branches(a.sign)[a.six_mates]))):
            p.error("--extra-block requires a valid degree-eight subcase")
        if a.second_center_counts and (a.extra_block is None or not a.paired_counts):
            p.error("--second-center-counts requires a fixed extra block and --paired-counts")
        run(a.sign, a.seconds, a.conflicts, a.packing_index, a.single, a.mate_layout,
            a.fourth_mate, a.paired_counts, a.six_mates, a.leaf_degree, a.extra_block,
            a.second_center_counts)
