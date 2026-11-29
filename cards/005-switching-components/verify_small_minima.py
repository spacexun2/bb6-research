"""Enumerate the exact minima with 2 <= m <= 6 and 0 <= d <= 2."""

from collections import Counter
from itertools import combinations, product


EXPECTED_MINIMA = {
    2: (4, 4, 4),
    3: (8, 8, 8),
    4: (16, 12, 12),
    5: (32, 16, 16),
    6: (64, 26, 26),
}


def product_rows(m):
    """Return each X-column of P_m as a Y-polynomial, up to its sign."""
    return [
        Counter(sum(subset) for subset in combinations(range(m), x))
        for x in range(m + 1)
    ]


def coefficient_mass(rows, multiplier):
    mass = 0
    for row in rows:
        shifted = Counter()
        for offset, weight in enumerate(multiplier):
            if weight:
                for exponent, count in row.items():
                    shifted[exponent + offset] += weight * count
        mass += sum(abs(value) for value in shifted.values())
    return mass


def minimum_mass(rows, m, d):
    # Q = 1 gives mass 2**m. The first and last X-columns of P_m Q
    # alone contribute 2 * ||Q||_1, so the finite cutoff is exhaustive.
    best = 2**m
    cutoff = best // 2
    checked = 0
    for q in product(range(-cutoff, cutoff + 1), repeat=d + 1):
        # Overall sign leaves the mass unchanged. Skip the zero polynomial.
        if next((value for value in q if value), 0) <= 0:
            continue
        if sum(abs(value) for value in q) > cutoff:
            continue
        best = min(best, coefficient_mass(rows, q))
        checked += 1
    return best, checked


def main():
    total_checked = 0
    print(" m | L_m(0) L_m(1) L_m(2)")
    for m, expected in EXPECTED_MINIMA.items():
        rows = product_rows(m)
        results = [minimum_mass(rows, m, d) for d in range(3)]
        observed = tuple(mass for mass, _ in results)
        if observed != expected:
            raise AssertionError((m, observed, expected))
        total_checked += sum(checked for _, checked in results)
        print(f"{m:2d} |" + "".join(f"{mass:7d}" for mass in observed))
    if total_checked != 27_900:
        raise AssertionError(total_checked)
    print(f"Checked {total_checked:,} multipliers across the listed cases.")


if __name__ == "__main__":
    main()
