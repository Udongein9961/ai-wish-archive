"""Recompute the elementary point-degree ranges needed by the exterior model."""

from itertools import product


def histograms(values, size, square_budget):
    if len(values) == 1:
        if size * values[0] ** 2 <= square_budget:
            yield (size,)
        return
    v = values[-1]
    for count in range(min(size, square_budget // (v * v)) + 1):
        for counts in histograms(values[:-1], size - count, square_budget - count * v * v):
            yield (*counts, count)


def paired_incidence_minimum(k):
    return (2 * k * (k - 1) + (k if k % 2 == 0 else 0) + 2) // 3


def least_charge(profile, order, total, square_sum):
    t = (order - 1) // 2
    y = sorted(v for v, c in profile for _ in range(c))
    charge = 0
    wanted = 2 * square_sum
    capacity = []
    for v, count in profile:
        remaining = y.copy()
        remaining.remove(v)
        a, g = (t + v) // 2, (t - v) // 2
        low = sum(remaining[:2 * a])
        high = min(sum(remaining[len(remaining) - 2 * a:]),
                   2 * ((order * t + total) // 3 - a * t - paired_incidence_minimum(g)),
                   total - v + 2 * ((order * t - total) // 3 - g * t - paired_incidence_minimum(a)),
                   (2 * (order - 1) - 2 * v * v + total - v) // 2)
        high -= (high - low) % 2
        if high < low:
            return None
        base = count * (2 * low - total + v)
        wanted -= base
        charge += abs(v) * base
        capacity.append((abs(v), 2 * count * (high - low)))
    if wanted < 0:
        return None
    for weight, limit in sorted(capacity):
        filled = min(wanted, limit)
        wanted -= filled
        charge += weight * filled
    return None if wanted else charge


def check(order, maximum):
    h = order - 1
    t = h // 2
    values = list(range(t % 2, t + 1, 2))
    tested_absolute = tested_signed = 0
    for counts in histograms(values, order, order * h // 2):
        if not any(v > maximum and c for v, c in zip(values, counts)):
            continue
        a, b, c = (sum(count * v ** power for v, count in zip(values, counts)) for power in (1, 2, 3))
        lower = max(2 * w * b - sum(count * (a - v) * abs(v - w) for v, count in zip(values, counts))
                    for w in range(0, t + 1))
        constant = (18 * (t - 4) * order * h - order * (order - 9) * h * h // 4
                    + 18 * h * a - (36 * (t - 4) + 9) * b - 18 * c)
        if constant - 9 * lower + a * a < 0:
            continue
        tested_absolute += 1
        for parts in product(*(range(c + 1) if v else (0,) for v, c in zip(values, counts))):
            profile = [(d, count) for v, n, i in zip(values, counts, parts)
                       for d, count in ((-v, i), (v, n - i)) if count]
            total = sum(v * count for v, count in profile)
            if total < 0 or (order * t + total) % 6 or constant - 9 * lower + total * total < 0:
                continue
            tested_signed += 1
            charge = least_charge(profile, order, total, b)
            if charge is not None and constant - 9 * max(charge, lower) + total * total >= 0:
                raise ValueError(f"Degree bound not reproduced at order {order}: {profile}")
    print(f"order {order}: maximum doubled deviation {maximum}; "
          f"{tested_absolute} dangerous absolute profiles and {tested_signed} signed profiles checked")


if __name__ == "__main__":
    check(31, 5)
    check(33, 4)
