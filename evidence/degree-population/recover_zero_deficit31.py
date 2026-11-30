"""Find exact weighted-row certificates for complete native seven-pair sides."""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
from scipy.optimize._highspy import _core as highs
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, vstack

from selected_extension import model
from seven_pair_catalog import MATES, template_edges, templates


HERE = Path(__file__).resolve().parent
MASS = 190


def exact_margin(matrix, weights, mass):
    if isinstance(weights, dict):
        if set(weights) != {"contradictoryBounds"}:
            raise ValueError("Unexpected certificate keys")
        row = weights["contradictoryBounds"]
        if type(row) is not int or not 0 <= row < len(matrix.bounds):
            raise ValueError("Invalid contradictory row")
        lower, upper = matrix.bounds[row]
        if lower is None or upper is None:
            raise ValueError("The contradictory row needs both sides")
        return upper - lower
    terms = Counter()
    multipliers = {}
    target = 0
    for row, m in weights:
        if type(row) is not int or type(m) is not int or not m or row in multipliers:
            raise ValueError("Invalid certificate weight")
        if not 0 <= row <= len(matrix.bounds):
            raise ValueError("Invalid certificate row")
        lower, upper = (None, mass) if row == len(matrix.bounds) else matrix.bounds[row]
        bound = upper if m > 0 else lower
        if bound is None:
            raise ValueError("Weight uses a missing row side")
        multipliers[row] = m
        target += m * bound
    for row, col, value in zip(*matrix.values):
        if row in multipliers:
            terms[col] += value * multipliers[row]
    if multipliers.get(len(matrix.bounds), 0):
        floor = multipliers[len(matrix.bounds)] + min(0, min(terms.values(), default=0))
    else:
        floor = min(0, min(terms.values(), default=0))
    return target - mass * min(0, floor)


def get_ray(matrix, seconds, presolve, mass):
    mat = vstack((matrix.sparse(), csr_matrix(np.ones((1, matrix.width)))), format="csc")
    lower, upper = zip(*matrix.bounds, (None, mass))
    lp = highs.HighsLp()
    lp.num_col_, lp.num_row_ = mat.shape[1], mat.shape[0]
    lp.col_cost_ = np.zeros(lp.num_col_)
    lp.col_lower_ = np.zeros(lp.num_col_)
    lp.col_upper_ = np.full(lp.num_col_, highs.kHighsInf)
    lp.row_lower_ = [(-highs.kHighsInf if b is None else b) for b in lower]
    lp.row_upper_ = [(highs.kHighsInf if b is None else b) for b in upper]
    sparse = highs.HighsSparseMatrix()
    sparse.num_col_, sparse.num_row_ = lp.num_col_, lp.num_row_
    sparse.format_ = highs.MatrixFormat.kColwise
    sparse.start_, sparse.index_, sparse.value_ = mat.indptr, mat.indices, mat.data
    lp.a_matrix_ = sparse
    solver = highs._Highs()
    solver.setOptionValue("output_flag", False)
    solver.setOptionValue("threads", 1)
    solver.setOptionValue("solver", "simplex")
    solver.setOptionValue("presolve", presolve)
    solver.setOptionValue("time_limit", seconds)
    solver.passModel(lp)
    solver.run()
    status = solver.getModelStatus()
    if status != highs.HighsModelStatus.kInfeasible:
        return status.name, None
    _, present, ray = solver.getDualRay()
    return status.name, ray if present else None


def soft_dual(matrix, seconds, mass):
    row_map = [(i, sign) for i, (lo, hi) in enumerate(matrix.bounds)
               for sign, side in ((-1, lo), (1, hi)) if side is not None]
    ids, signs = np.array(row_map).T
    sparse = matrix.sparse()[ids].multiply(signs[:, None]).tocsr()
    costs = [sign * matrix.bounds[i][sign > 0] for i, sign in row_map]
    columns = hstack((-sparse.T, csr_matrix(-np.ones((matrix.width, 1)))), format="csr")
    last = csr_matrix([costs + [mass]])
    answer = linprog(np.ones(len(row_map) + 1),
                     A_ub=vstack((columns, last), format="csr"),
                     b_ub=np.r_[np.zeros(matrix.width), -1], method="highs-ipm",
                     options={"time_limit": seconds, "threads": 1})
    if not answer.success:
        return answer.message, None
    values = np.zeros(len(matrix.bounds))
    for (i, sign), val in zip(row_map, answer.x):
        values[i] += sign * val
    return "soft dual", values


def certify(matrix, seconds, output, soft_seconds, mass=MASS):
    sparse = matrix.sparse()
    for row, (lo, hi) in enumerate(matrix.bounds):
        if lo is not None and hi is not None and hi < lo:
            proof = {"contradictoryBounds": row}
        elif sparse.indptr[row] == sparse.indptr[row + 1] and lo is not None and lo > 0:
            proof = [(row, -1)]
        elif sparse.indptr[row] == sparse.indptr[row + 1] and hi is not None and hi < 0:
            proof = [(row, 1)]
        else:
            continue
        margin = exact_margin(matrix, proof, mass)
        if margin >= 0:
            raise ValueError(("Invalid direct row certificate", row, margin))
        output.write_text(json.dumps(proof, separators=(",", ":")) + "\n", encoding="ascii")
        return "direct row contradiction", margin
    status, ray = get_ray(matrix, seconds, "off", mass)
    if ray is None and soft_seconds:
        status, ray = soft_dual(matrix, soft_seconds, mass)
    if ray is None:
        return status, None
    best, weights = 0, None
    largest = max(abs(x) for x in ray)
    if not largest:
        return "empty ray", None
    for sign in (1, -1):
        scaled = ray * (sign / largest)
        for magnitude in range(3, 13):
            trial = []
            for row, val in enumerate(scaled):
                m = round(10 ** magnitude * float(val))
                lo, hi = (None, mass) if row == len(matrix.bounds) else matrix.bounds[row]
                if (m > 0 and hi is not None) or (m < 0 and lo is not None):
                    trial.append((row, m))
            bound = exact_margin(matrix, trial, mass)
            if bound < best:
                best, weights = bound, trial
        if weights is not None:
            output.write_text(json.dumps(weights, separators=(",", ":")) + "\n", encoding="ascii")
            return status, best
    return "no exact separator from ray", None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shard", type=int)
    parser.add_argument("stride", type=int)
    parser.add_argument("--seconds", type=float, default=25)
    parser.add_argument("--soft-seconds", type=float, default=0)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    maxima = json.loads((HERE / "zero-pack.json").read_text())["7"]
    candidates = [(m, maxima[str(m)]) for m, _ in templates() if maxima[str(m)] >= 5]
    results = {}
    for sign, capacity in candidates[args.shard::args.stride]:
        out = HERE / f"zero-deficit31-ray-{sign}.json"
        matrix = model(31, MATES | set(template_edges(sign)), (), 0,
                       packing_range=(5, capacity), codegree_cap=7)
        if args.check:
            result = exact_margin(matrix, json.loads(out.read_text()), MASS)
            if result >= 0:
                raise ValueError((sign, result))
        elif out.is_file():
            margin = exact_margin(matrix, json.loads(out.read_text()), MASS)
            if margin >= 0:
                raise ValueError((sign, margin))
            result = "replayed", margin
        else:
            result = certify(matrix, args.seconds, out, args.soft_seconds)
        results[sign] = result
        print(sign, result, flush=True)
    kind = "check" if args.check else "ray"
    (HERE / f"zero-deficit31-{kind}-shard-{args.shard}.json").write_text(json.dumps(results) + "\n")


if __name__ == "__main__":
    main()
