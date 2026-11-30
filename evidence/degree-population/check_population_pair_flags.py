"""Test degree populations with six-point flags and broader common-neighbor graphs."""

import argparse
from functools import lru_cache
import json
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, diags, hstack, vstack

from replay_population33_without_deficits import check as check_separator


HERE = Path(__file__).resolve().parent
SAIL = HERE.parents[1] / "sail"
FLAGS = run_path(str(SAIL / "edge-root-flags.py"))
NEAR = FLAGS["max31"]["kit"]


@lru_cache(None)
def elementary_diagrams(order, a, b, w):
    capacity = order + w - 2 * (a + b)
    if min(a, b) < w or capacity < 0:
        return ()
    return tuple(g for g in NEAR["shapes"](w - 1, False, capacity)
                 if NEAR["spect"]["matching_cover"](g, capacity))


def row_scaling(matrix):
    return np.maximum(1, np.asarray(abs(matrix).max(axis=1).toarray()).ravel())


def rounded_vector(vec):
    peak = max(abs(v) for v in vec)
    vector = tuple(round(2048 * float(v) / float(peak)) for v in vec)
    return min(vector, tuple(-v for v in vector))


def positive_semidefinite_row(mats, index, vector):
    size, block = mats[index]
    if len(vector) != size or not all(type(v) is int and abs(v) <= 2048 for v in vector):
        raise ValueError("Invalid integer Gram vector")
    if int(abs(block).max()) * sum(map(abs, vector))**2 >= 2**63:
        raise ValueError("Gram row could overflow the integer matrix")
    coeff = np.asarray(vector, dtype=np.int64)
    return csr_matrix(-np.outer(coeff, coeff).ravel() @ block)


def cut_contradiction(equal, upper, target, row_scale, upper_scale, scaled, cuts):
    le = equal.shape[0]
    columns = hstack((scaled.T, cuts.T), format="csr")
    dual = linprog(-np.r_[target / row_scale, np.zeros(upper.shape[0])], A_ub=columns,
                   b_ub=np.zeros(equal.shape[1]), bounds=[(-1, 1)] * le + [(-1, 0)] * upper.shape[0],
                   method="highs", options={"threads": 1, "time_limit": 180})
    if not dual.success:
        return None
    for exponent in (9, 12, 15, 18, 21, 24):
        weights = []
        for side, values in enumerate((dual.x[:le] / row_scale, dual.x[le:] / upper_scale)):
            weights.extend([side, i, w] for i, x in enumerate(values) if (w := round(10**exponent * float(x))))
        try:
            margin = check_separator((equal, upper, target, np.zeros(upper.shape[0], dtype=np.int64)), 2, weights)
        except ValueError:
            continue
        return weights, margin
    return None


def gram_cuts(A, target, order, child, rounds, path, replay):
    E, target, mats = FLAGS["quadratic_data"](A, target, order, child)
    book = json.loads(path.read_text()) if replay else None
    if replay:
        rows = {(i, tuple(z)): positive_semidefinite_row(mats, i, z) for i, z in book["squares"]}
        upper = vstack(list(rows.values()), format="csr")
        margin = check_separator((E, upper, target, np.zeros(upper.shape[0], dtype=np.int64)), 2, book["weights"])
        if margin != book["margin"]:
            raise ValueError("Archive margin differs")
        return {"verifiedMargin": margin, "cuts": len(rows)}
    seed = json.loads((SAIL / "edge-root-gram31-certificates" / "p0.json").read_text())["squares"]
    rows = {}
    for i, ((d, _), vectors) in enumerate(zip(mats, seed)):
        for vector in vectors:
            if len(vector) != d or not any(vector):
                continue
            rounded = rounded_vector(vector)
            rows[(i, rounded)] = positive_semidefinite_row(mats, i, rounded)
    peaks = row_scaling(E)
    scaled = diags(1 / peaks) @ E
    for step in range(rounds):
        upper = vstack(list(rows.values()), format="csr")
        scales = row_scaling(upper)
        cuts = diags(1 / scales) @ upper
        sol = linprog(np.zeros(E.shape[1]), A_eq=scaled, b_eq=target / peaks, A_ub=cuts,
                      b_ub=np.zeros(len(rows)), method="highs", options={"threads": 1, "time_limit": 120})
        if sol.status == 2:
            certificate = cut_contradiction(E, upper, target, peaks, scales, scaled, cuts)
            if certificate is None:
                return {"status": "no exact separator", "cuts": len(rows)}
            weights, margin = certificate
            book = {"squares": list(rows), "weights": weights, "margin": margin}
            path.write_text(json.dumps(book, separators=(",", ":")) + "\n")
            return {"verifiedMargin": margin, "cuts": len(rows)}
        if not sol.success:
            return {"status": sol.message, "cuts": len(rows)}
        count = len(rows)
        minimum = 0.0
        for i, (d, block) in enumerate(mats):
            cell = (block @ sol.x).reshape(d, d)
            eig, vectors = np.linalg.eigh((cell + cell.T) / 2)
            minimum = min(minimum, float(eig[0]))
            for j in np.flatnonzero(eig < -1e-7 * max(1, float(eig[-1])))[:4]:
                rounded = rounded_vector(vectors[:, j])
                name = (i, rounded)
                if name not in rows:
                    rows[name] = positive_semidefinite_row(mats, i, rounded)
        print("round", step + 1, "cut count", len(rows), "least eigenvalue", minimum, flush=True)
        if len(rows) == count:
            return {"status": "no new cut", "cuts": count}
    return {"status": "round limit", "cuts": len(rows)}


def run(source, indices, gram, lp_cuts, atlas, replay):
    data = json.loads(source.read_text())
    order = data["order"]
    if not atlas:
        FLAGS["edge_histograms"].__wrapped__.__globals__["diagrams"] = elementary_diagrams
    children = FLAGS["child_columns"]()
    base, columns = FLAGS["old"]["build"](order)
    if len(children) != columns:
        raise ValueError("Marked six-point catalog size changed")
    tag = "atlas" if atlas else "elementary"
    mode = f"gram-cuts{lp_cuts}" if lp_cuts else f"gram{gram}" if gram else "linear"
    for i in indices:
        profile = {int(k): v for k, v in data["signedProfiles"][i].items()}
        A, rhs, child = FLAGS["matrix"](order, profile, children, FLAGS["old"]["model"](order, profile, base, columns))
        path = HERE / f"population-flags-{order}-{tag}-{mode}-{i}.json"
        print("case", i, "degree population", profile, "matrix", A.shape, flush=True)
        if lp_cuts:
            result = gram_cuts(A, rhs, order, child, lp_cuts, path, replay)
        elif gram:
            result = FLAGS["quadratic_test"](A, rhs, order, child, gram, path, replay)
        else:
            result = FLAGS["relaxation"](A, rhs, child, order, 100, path, replay)
        print(i, result, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("indices", nargs="+", type=int)
    parser.add_argument("--gram", type=int, default=0)
    parser.add_argument("--lp-cuts", type=int, default=0)
    parser.add_argument("--atlas", action="store_true")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    if args.gram and args.lp_cuts:
        parser.error("select only one Gram solver")
    run(args.source, args.indices, args.gram, args.lp_cuts, args.atlas, args.replay)
