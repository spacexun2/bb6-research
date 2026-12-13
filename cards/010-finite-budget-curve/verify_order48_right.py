"""Check the square-slope data and exact arithmetic for the right of order 48.

Run with python -I -B verify_order48_right.py. Only the Python standard
library and the two adjacent, versioned certificate modules are needed.
The decimal output at the end plays no part in the comparisons.
"""

from collections import Counter
from fractions import Fraction as F
from math import sqrt
from pathlib import Path
from runpy import run_path


def same_peak(src, target, q):
    """A translation changes the free phase. Reflection also conjugates it."""
    return any(
        Counter({(shift + sign * r) % q: count for r, count in src.items()})
        == target
        for sign in (1, -1)
        for shift in range(q)
    )


def verify_periods():
    base = Path(__file__).resolve().parent.parent / "006-polynomial-slopes"
    phase = run_path(str(base / "verify_peaks.py"))
    next_peak = run_path(str(base / "verify_next_peak.py"))
    phase["verify_constants"]()
    next_peak["verify_large_orders"](phase["exponential_bounds"])
    peaks = phase["ACTIVE"] | next_peak["NEW_PEAKS"]
    assert next_peak["FIRST_LARGE_ORDER"] == 176
    assert next_peak["INACTIVE_UPPER"] == F(3689, 10000)
    assert peaks[48][:2] == (36898, 36899)
    expected = {1: {1, 3, 4, 7, 8, 11, 12}, 2: {5, 13, 15, 16, 20, 24}, 4: {48}}
    assert set(peaks) == set.union(*expected.values())
    totals = Counter()
    classes = 0
    for q in range(1, 176):
        reps, size, phi = phase["phase_classes"](q)
        classes += len(reps)
        if q not in peaks:
            for r in reps:
                phase["verify_upper"](q, r, F(3689, 10000))
            continue

        lo, hi, a, sample = peaks[q]
        lower, upper = F(lo, 100000), F(hi, 100000)
        if q != 48:
            assert lower > F(36899, 100000)
        phase["verify_lower"](q, a, sample, lower)
        target = phase["square_residues"](q, a)
        winners = set()
        for r in reps:
            src = phase["square_residues"](q, r)
            if same_peak(src, target, q):
                phase["verify_upper"](q, r, upper)
                winners.update(next_peak["signed_square_class"](q, r))
            else:
                # Strict separation from a witnessed lower bound.
                phase["verify_upper"](q, r, lower - F(1, 1000))
        k = len(winners)
        assert a in winners and k % size == 0 and phi % k == 0
        assert q in expected[phi // k]
        totals[phi // k] += phi
        if q == 48:
            assert winners == {11, 13, 35, 37}
        print(f"q={q:2}  phi={phi:2}  k={k:2}  maximizing numerators={sorted(winners)}")
    assert classes == 368
    assert totals == {1: 29, 2: 48, 4: 16}
    print(f"Orders 1..175: {classes} classes. Orders >=176: Gauss bound verified.")
    print("Sum of phi grouped by phi/k:", dict(sorted(totals.items())))
    return totals


# Each pair (a, b) represents a + b sqrt(33) over the rationals.
def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def mul(x, y):
    return x[0] * y[0] + 33 * x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def scale(x, n):
    return n * x[0], n * x[1]


def verify_cost(totals):
    # H = h_*/delta = 2/sqrt(33). The two gaps serve different orbits.
    assert F(1, 3)**2 * 33 < 4 < F(7, 20)**2 * 33
    assert 2 * F(7, 20) / 20000 < F(1, 1000)  # T: 2 h_*
    assert F(27, 20) / 20000 < F(1, 1000)     # q=48: delta + h_*
    assert F(27, 20) / 20000 == F(27, 400000)
    assert F(36898, 100000) - F(27, 400000) > F(3689, 10000)

    # Normalize by delta. The orbit costs contribute 77 - 48 H.
    one = (F(1), F(0))
    H = (F(0), F(2, 33))
    inv_2H = (F(0), F(1, 4))
    assert mul(scale(H, 2), inv_2H) == one
    t = totals[1] + totals[2]
    k48 = totals[4] // 4
    exact = add(scale(one, t), scale(H, -totals[2]))
    gap48 = add(one, H)
    linear = add(scale(H, t), scale(gap48, k48))
    squares = add(scale(mul(H, H), totals[1] + 2 * totals[2]),
                  scale(mul(gap48, gap48), k48))
    assert linear == mul(inv_2H, squares)
    slope = add(exact, linear)
    assert slope == (81, 2)

    # The matching weights on the highest peaks are 1, 2 and 1+sqrt(33)/2.
    w = (F(1), F(1, 2))
    assert mul(w, H) == gap48
    assert 33 < (2 * (4 - 1))**2  # w < 4
    mass = add(scale(one, t), scale(w, k48))
    square_mass = add(scale(one, totals[1] + 2 * totals[2]), scale(mul(w, w), k48))
    assert mass == slope and square_mass == scale(mass, 2)
    assert sum(totals.values()) == 93 and 4 * 33 < (93 - 81)**2

    print("Both offsets < 1/1000, below the peak gaps. Primal and dual costs agree.")
    print("Slope in 2c: 81 + 2 sqrt(33) < 93.")
    print("Slope in c (rounded):", (81 + 2 * sqrt(33)) / 2)
    print("Certified interval length in c (rounded):", (81 + 2 * sqrt(33)) / 40000)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("This verifier needs assertions enabled.")
    verify_cost(verify_periods())
