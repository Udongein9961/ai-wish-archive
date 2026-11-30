"""Replay reverse unit propagation on a regenerated formula."""

from pysat.solvers import Solver


def check(formula, lines):
    finished = False
    with Solver(name="minisat22", bootstrap_with=formula) as checker:
        for step, line in enumerate(lines, start=1):
            values = [int(value) for value in line.split()]
            if finished or not values or values[-1] != 0 or 0 in values[:-1]:
                raise ValueError(f"Malformed proof addition {step}")
            clause = values[:-1]
            consistent, _ = checker.propagate(assumptions=[-value for value in clause])
            if consistent:
                raise ValueError(f"Addition {step} fails reverse unit propagation")
            checker.add_clause(clause)
            finished = not clause
    if not finished:
        raise ValueError("Proof does not end with the empty clause")
