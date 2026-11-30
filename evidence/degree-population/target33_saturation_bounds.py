"""Exact lower bounds for saturated edges between the two degree classes."""

from math import comb


def max_square_sum(total, nonzero):
    if nonzero == 0 and total == 0:
        return 0
    if not 1 <= nonzero <= total:
        raise ValueError('inconsistent slack support')
    return (total - nonzero + 1) ** 2 + nonzero - 1


def bounds():
    rows = []
    pending = []
    for da in range(1, 10, 2):
        db = 9 - da
        possible = []
        for la in range(1, da + 1):
            for lb in (range(1, db + 1) if db else (0,)):
                squares = max_square_sum(da, la) + max_square_sum(db, lb)
                moment = 54 + 5 * da + 2 * db - squares
                spokes = 3 * (15 - la) + 2 * da
                m_ab = max(moment, spokes, 45 - 3 * da)
                loose_b = 8 * lb - db
                above_six = 10 * min(la, da - la) + da - la
                m_aa = 591 - 2 * da - 4 * comb(15, 2) - 3 * ((75 + da) // 2)
                possible.append((m_ab, m_ab - loose_b, m_ab - loose_b - above_six, m_aa))
                # A tight B has at least one more saturated neighbor than
                # its red-neighbor slack. Count that slack over all tight B.
                total_red_slack = 81 + db - 9 * lb - squares
                tight_b = 18 - lb
                if m_ab - loose_b <= 2 * tight_b and total_red_slack <= tight_b:
                    pending.append((da, la, lb))
        rows.append((da, *(min(v[i] for v in possible) for i in range(4))))
    return rows, pending


if __name__ == '__main__':
    expected = [
        (1, 44, 10, 10, 55), (3, 42, 24, 12, 48), (5, 52, 30, 15, 41),
        (7, 53, 40, 15, 34), (9, 54, 54, 15, 27),
    ]
    actual, pending = bounds()
    if actual != expected or pending != [(1, 1, 8)]:
        raise ValueError(f'bound table mismatch: {actual}, {pending}')
    print('A slack | cross max-eight | B tight | B tight and A within one | A–A max-eight')
    for row in actual:
        print(*row)
    print('unresolved selector row by arithmetic alone', pending[0])
