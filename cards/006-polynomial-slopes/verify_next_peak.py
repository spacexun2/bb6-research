"""Certify the first failure of the half-of-conjugates peak condition."""

from fractions import Fraction
from math import gcd
from pathlib import Path
from runpy import run_path
import sys


BASE = Path(__file__).resolve().with_name("verify_peaks.py")
FIRST_LARGE_ORDER = 176
INACTIVE_UPPER = Fraction(3689, 10000)
START_LEVEL = Fraction(9, 20)
NEW_BREAKS = (13, 24, 20, 11, 15, 48)

# Bounds in units of 1/100000, then witness numerator and phase index.
NEW_PEAKS = {
    11: (39810, 39812, 1, 518),
    13: (42093, 42095, 1, 768),
    15: (38584, 38586, 1, 270),
    20: (40644, 40646, 1, 576),
    24: (41587, 41590, 5, 576),
    48: (36898, 36899, 11, 894),
}


def verify_large_orders(exponential_bounds):
    # rho = 3/4, summing the first three terms and bounding the tail by
    # sum_{k>=4} rho**k / 2.
    assert exponential_bounds(Fraction(288, 1000))[0] > Fraction(4, 3)
    assert 141**2 < 2 * 100**2 and 173**2 < 3 * 100**2
    gauss_scale = Fraction(107, 1000)
    assert Fraction(2, FIRST_LARGE_ORDER) < gauss_scale**2
    series_bound = (
        Fraction(3, 4)
        + Fraction(9, 16) * Fraction(100, 141)
        + Fraction(27, 64) * Fraction(100, 173)
        + Fraction(81, 128)
    )
    assert Fraction(144, 1000) + gauss_scale * series_bound < INACTIVE_UPPER


def signed_square_class(q, a):
    return {
        sign * a * u * u % q
        for u in range(q)
        if gcd(u, q) == 1
        for sign in (-1, 1)
    }


def verify():
    if sys.flags.optimize:
        raise RuntimeError("Run this certificate with assertions enabled.")

    base = run_path(str(BASE))
    base["verify_constants"]()
    verify_large_orders(base["exponential_bounds"])
    square_residues = base["square_residues"]
    phase_classes = base["phase_classes"]
    verify_lower = base["verify_lower"]
    verify_upper = base["verify_upper"]
    peaks = base["ACTIVE"] | NEW_PEAKS

    # Reflection plus translation on the residue multiset, preserving counts.
    assert {(12 - r) % 24: n for r, n in square_residues(24, 5).items()} == (
        square_residues(24, 7)
    )
    winners_24 = signed_square_class(24, 5) | signed_square_class(24, 7)
    winners_48 = signed_square_class(48, 11)
    assert winners_24 == {5, 7, 17, 19}
    assert winners_48 == {11, 13, 35, 37}

    bounds = {}
    checked_classes = finest = 0
    for q in range(1, FIRST_LARGE_ORDER):
        representatives, class_size, totient = phase_classes(q)
        checked_classes += len(representatives)
        if q in peaks:
            lo, hi, numerator, phase = peaks[q]
            lo, hi = Fraction(lo, 100000), Fraction(hi, 100000)
            verify_lower(q, numerator, phase, lo)
            bounds[q] = lo, hi, totient
        else:
            hi = INACTIVE_UPPER

        if q == 24:
            assert 2 * len(winners_24) == totient
            assert Fraction(338, 1000) < lo
        elif q == 48:
            assert 2 * len(winners_48) < totient == 16
            assert Fraction(326, 1000) < lo
        elif q in peaks:
            assert 2 * class_size >= totient

        for a in representatives:
            level = hi
            if q == 24 and a not in winners_24:
                level = Fraction(338, 1000)
            if q == 48 and a not in winners_48:
                level = Fraction(326, 1000)
            finest = max(finest, verify_upper(q, a, level))

    assert bounds.keys() == peaks.keys()
    assert all(bounds[q][0] > START_LEVEL for q in base["ACTIVE"])
    assert START_LEVEL > bounds[NEW_BREAKS[0]][1]
    for higher, lower in zip(NEW_BREAKS, NEW_BREAKS[1:]):
        assert bounds[higher][0] > bounds[lower][1]
    assert bounds[48][0] > INACTIVE_UPPER

    orbit_weight = sum(bounds[q][2] for q in base["ACTIVE"])
    slopes = [orbit_weight]
    for q in NEW_BREAKS[:-1]:
        orbit_weight += bounds[q][2]
        slopes.append(orbit_weight)
    assert slopes == [31, 43, 51, 59, 69, 77]
    print(f"Certified orders 1–175 ({checked_classes} phase classes); finest grid 1/{finest}.")
    print("All orders q >= 176 satisfy A_q < .3689.")
    print(f"Maximum classes: q=24 {sorted(winners_24)}, q=48 {sorted(winners_48)}.")
    for q, (lo, hi, totient) in sorted(bounds.items()):
        print(f"q={q:2}, phi={totient:2}, {float(lo):.5f} < A_q < {float(hi):.5f}")

    for q in (None, *NEW_BREAKS):
        lo, hi = (START_LEVEL, START_LEVEL) if q is None else bounds[q][:2]
        other_bounds = [entry for order, entry in bounds.items() if order != q]
        c_low = sum(n * max(0, a - hi) / 2 for a, _, n in other_bounds)
        c_high = sum(n * max(0, b - lo) / 2 for _, b, n in other_bounds)
        label = "start" if q is None else f"q={q}"
        print(f"{label}: {float(c_low):.6f} < c < {float(c_high):.6f}")


if __name__ == "__main__":
    verify()
