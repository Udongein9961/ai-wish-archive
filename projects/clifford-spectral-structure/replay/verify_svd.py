"""Independent Kronecker-product and LAPACK verification of the Node results."""
import json
import os
import platform
from pathlib import Path
from statistics import median
from time import perf_counter

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np


ROOT = Path(__file__).resolve().parent
I = np.eye(2)
X = np.array([[0., 1.], [1., 0.]])
Z = np.diag([1., -1.])
LOCAL = (I, X, Z, X @ Z)


def materialize(labels, coeffs, n):
    matrix = np.zeros((2**n, 2**n))
    for label, coefficient in zip(labels, coeffs, strict=True):
        block = np.ones((1, 1))
        for k in reversed(range(n)):
            x = (label >> k) & 1
            z = (label >> (k+n)) & 1
            block = np.kron(block, LOCAL[x+2*z])
        matrix += coefficient * block
    return matrix


def main():
    data = json.loads((ROOT / "results.json").read_text(encoding="utf-8"))["spectral"]
    repairs = json.loads((ROOT / "repair-results.json").read_text(encoding="utf-8"))
    repair_errors = {}
    comparisons = []
    for case in data["denseFixtures"]:
        start = perf_counter()
        matrix = materialize(case["labels"], case["coeffs"], case["n"])
        build_ms = 1000 * (perf_counter() - start)
        expected = np.repeat(case["values"], case["multiplicity"])
        np.linalg.svd(matrix, compute_uv=False)  # warm up the backend
        samples = []
        for _ in range(3):
            start = perf_counter()
            actual = np.sort(np.linalg.svd(matrix, compute_uv=False)**2)
            samples.append(1000 * (perf_counter() - start))
        np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-10)
        comparisons.append(dict(seed=case["seed"], size=len(matrix), buildMs=build_ms,
                                svdMedianMs=median(samples), samplesMs=samples,
                                maxAbsoluteSquaredError=float(max(abs(actual-expected))),
                                normalizedError=float(max(abs(actual-expected))/max(expected))))
        sample = repairs["sample"]
        if (case["seed"],case["n"]) == (sample["seed"],sample["n"]):
            matrix += materialize([sample["extra"]],[sample["extraCoeff"]],case["n"])
            perturbed = np.sort(np.linalg.svd(matrix, compute_uv=False))
            retained = np.sort(np.repeat(np.sqrt(sample["values"]), sample["multiplicity"]))
            repair_errors["hiddenFilter"] = float(max(abs(perturbed-retained)))
            assert repair_errors["hiddenFilter"] <= sample["restricted"]["best"]["cost"] + 1e-10

    h2 = data["hydrogen"]
    h = materialize(h2["labels"], h2["coeffsTimes10000"], 2)
    labels, coeffs = zip(*h2["gram"], strict=True)
    np.testing.assert_array_equal(h.T @ h, materialize(labels, coeffs, 2))
    # Ordinary parity reduction into even and odd occupancy sectors.
    blocks = [h[np.ix_(indices, indices)] for indices in ([0,3], [1,2])]
    from_blocks = np.sort(np.abs(np.concatenate([np.linalg.eigvalsh(b) for b in blocks])))
    np.testing.assert_allclose(from_blocks, np.sort(np.linalg.svd(h, compute_uv=False)))
    h2_approx = np.sort(np.sqrt(repairs["h2"]["values"]))
    repair_errors["h2"] = float(max(abs(from_blocks-h2_approx))/10000)
    assert repair_errors["h2"] <= repairs["h2"]["restricted"]["best"]["cost"]/10000

    example = data["alamouti"]
    a, b, c, d = example["symbols"]
    code = np.array([[a+1j*b, c+1j*d], [-c+1j*d, a-1j*b]])
    real = np.kron(code.real, I) + np.kron(code.imag, X @ Z)
    np.testing.assert_array_equal(real, materialize(example["labels"], example["realCoeffs"], 2))
    np.testing.assert_allclose(np.linalg.svd(code, compute_uv=False)**2, [30,30])
    np.testing.assert_array_equal(real.T @ real, 30*np.eye(4))

    # A phase changes the status of a cross term: J is real skew, iJ Hermitian.
    complex_a = I + 1j * (X @ Z)
    np.testing.assert_array_equal(complex_a.conj().T @ complex_a, 2*complex_a)
    output = dict(numpy=np.__version__, python=platform.python_version(),
                  lapack=np.show_config(mode="dicts")["Build Dependencies"]["lapack"],
                  threadRequest=1, comparisons=comparisons,
                  h2SingularValues=(from_blocks/10000).tolist(), alamoutiVerified=True,
                  complexPhaseCounterexample=True, maxSingularValueErrorsAfterDeletion=repair_errors)
    (ROOT / "svd-check.json").write_text(json.dumps(output, indent=2)+"\n", encoding="utf-8")
    print(f"{len(comparisons)} dense spectra verified. Largest normalized error "
          f"{max(c['normalizedError'] for c in comparisons):.3g}.")


if __name__ == "__main__":
    main()
