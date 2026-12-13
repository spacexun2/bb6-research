"""Exact checks for the four square-slope pieces in Theorem 2.

Run with python -I -B verify_order48_right.py. Only the Python standard
library and the two sibling certificate modules are needed. Floating
point is used only for the final illustrative printout.
"""

from collections import Counter
from fractions import Fraction as F
from math import sqrt
from pathlib import Path
from runpy import run_path


T = {1, 3, 4, 5, 7, 8, 11, 12, 13, 15, 16, 20, 24}
CUTOFF = F(361, 1000)
GAP = F(15, 1000)


def same_peak(src, target, q):
    """A translation changes the free phase. Reflection also conjugates it."""
    return any(
        Counter({(shift + sign * r) % q: count for r, count in src.items()})
        == target
        for sign in (1, -1)
        for shift in range(q)
    )


def verify_gauss(exponential_bounds):
    # Three explicit terms for rho = 3/4 and a geometric tail from j = 4.
    assert exponential_bounds(F(288, 1000))[0] > F(4, 3)
    assert F(141, 100)**2 < 2 and F(173, 100)**2 < 3
    assert F(2, 176) < F(107, 1000)**2
    series = F(3, 4) + F(9, 16) / F(141, 100) + F(27, 64) / F(173, 100) + F(81, 128)
    bound = F(144, 1000) + F(107, 1000) * series
    assert bound == F(375446601, 1040768000) < F(36074, 100000) < CUTOFF
    print(f"q >= 176: Gauss bound {bound} < 0.36074 < 0.361")


def verify_periods():
    base = Path(__file__).resolve().parent.parent / "006-polynomial-slopes"
    phase = run_path(str(base / "verify_peaks.py"))
    nxt = run_path(str(base / "verify_next_peak.py"))
    phase["verify_constants"]()
    verify_gauss(phase["exponential_bounds"])
    peaks = phase["ACTIVE"] | nxt["NEW_PEAKS"] | {9: (36743, 36744, 1, 622)}
    assert set(peaks) == T | {9, 48} and peaks[48][:2] == (36898, 36899)
    assert phase["SAMPLE_DENOMINATOR"] == 1536
    expected = {1: {1, 3, 4, 7, 8, 11, 12}, 2: {5, 13, 15, 16, 20, 24}}
    totals = Counter()
    classes = 0
    for q in range(1, 176):
        reps, size, phi = phase["phase_classes"](q)
        classes += len(reps)
        if q not in peaks:
            for r in reps:
                phase["verify_upper"](q, r, CUTOFF)
            continue

        lo, hi, a, sample = peaks[q]
        lower, upper = F(lo, 100000), F(hi, 100000)
        if q in T:
            assert lower > F(36899, 100000)
        phase["verify_lower"](q, a, sample, lower)
        target = phase["square_residues"](q, a)
        winners = set()
        for r in reps:
            src = phase["square_residues"](q, r)
            if same_peak(src, target, q):
                phase["verify_upper"](q, r, upper)
                winners.update(nxt["signed_square_class"](q, r))
            else:
                phase["verify_upper"](q, r, lower - GAP)
        k = len(winners)
        assert a in winners and k % size == 0 and phi % k == 0
        if q in T:
            assert q in expected[phi // k]
            totals[phi // k] += phi
        elif q == 48:
            assert phi == 16 and winners == {11, 13, 35, 37}
        else:
            assert q == 9 and reps == [1] and size == k == phi == 6
            print("q = 9: 0.36743 < A_9 < 0.36744, witness (1, 622/1536), k = 6")
    assert classes == 368 and totals == {1: 29, 2: 48}
    print("Orders 1..175: 368 classes. Outside T, 48 and 9 all peaks < 0.361.")
    print("T: 29 roots at ratio 1 and 48 at ratio 2. Order 48: maxima 11, 13, 35, 37.")
    print("All nonmaximal peaks at the listed orders have gap > 0.015.")
    return totals


def verify_ranges():
    # In the curved piece X=delta/h, Y=(Delta-delta)/h satisfy
    # 4 X^2+6 Y^2=39. X/Y increases from sqrt(33)/2 to 3 sqrt(2).
    x0sq, x1sq = F(33, 4), F(9)
    y0sq, y1sq = F(1), F(1, 2)
    assert 4*x0sq + 6*y0sq == 4*x1sq + 6*y1sq == 39
    assert 0 < x0sq/y0sq < x1sq/y1sq == 18
    assert 1 < x0sq < x1sq and 0 < y1sq < y0sq == 1
    # The two ratios give ordered breakpoints via r -> r/(1+r).
    # In pieces I to III, X >= sqrt(33)/2 and 0 < delta < Delta.
    assert F(1, 3)**2 < 1/x0sq < F(7, 20)**2
    alo, ahi, blo, bhi = (F(n, 100000) for n in (36898, 36899, 36743, 36744))
    delta_max = ahi - blo
    assert 0 < alo - bhi < delta_max == F(156, 100000)
    assert blo > CUTOFF and delta_max < alo - CUTOFF
    hmax = F(7, 20)*delta_max
    assert 0 < hmax < blo - CUTOFF  # lambda-h > 0.361 for positive h
    assert max(2*hmax, delta_max+hmax, 4*hmax) < GAP
    # At h=0 in IV, lambda-h >= 0.361 with equality at the last endpoint.
    assert alo - CUTOFF > delta_max and ahi - CUTOFF < F(8, 1000)
    excess = -29 + 4*(4**2 - 2*4)
    assert excess == 3 and excess <= 6 and excess - 6 < 0  # tied, then active
    print("Ranges: 0.00154 < Delta < 0.00156, h < 0.000546, all offsets < 0.015.")
    print("lambda-h > 0.361 before the final endpoint, equality there.")


def on_surd(poly, d):
    """For deg(poly) <= 2 return the exact pair at sqrt(d) by interpolation."""
    m, z, p = (F(poly(t)) for t in (-1, 0, 1))
    return z + d*((p+m)/2-z), (p-m)/2


def verify_costs(totals):
    # Every identity below is polynomial of degree at most 2 in each
    # independent variable X and Y. The 3 by 3 grid proves it identically.
    mass = sum(totals.values())
    squares = sum(k * n for k, n in totals.items())
    assert (mass, squares) == (77, 125)
    for x in (-1, 0, 1):
        for y in (-1, 0, 1):
            # (w48, u9, z48/h, relation E=0, b/h after simplification)
            cases = [
                (1+x, 0, 0, 4*x*x - 33, 81*x + 33),
                (1+x, 1-y, 0, 4*x*x + 6*y*y - 39, 87*x - 6*(x+y) + 39),
                (4, 1-y, x-3, 6*y*y - 3, 93*x + 3 - 6*y),
            ]
            for w, u, z, relation, target in cases:
                # The weights are x_i/h. In I the ninth-order residual is zero.
                assert w == 1 + x - z
                linear = mass + 4*w + 6*u
                square = squares + 4*w*w + 6*u*u
                cyclotomic = mass*x - totals[2] + 16*z
                dual = mass*x + 4*w*x - 6*u*y
                assert square - 2*linear == relation
                assert cyclotomic + linear == target
                assert dual - target == relation
            # IV at h=0: y <= 0, x and y now stand for delta and Delta-delta.
            assert mass*x + 16*x - 6*y == 93*x + 6*(x-(x+y))

    # In II, sqrt(39*(4X^2+6Y^2)) = 39 by the middle relation.
    # The two affine expressions reduce via X=sqrt(33)/2 or Y=sqrt(2)/2.
    assert on_surd(lambda t: (81 + 2*t)*(F(t, 2)) - 81*F(t, 2) - 33, 33) == (0, 0)
    assert on_surd(lambda t: -(6-3*t)*F(t, 2) - (3-6*F(t, 2)), 2) == (0, 0)
    print("Pieces I-IV: primal and dual identities verified.")


def verify_joins():
    # Put h=1 at each join by homogeneity. The square root in II is then 39.
    for d in (33, 2):
        def differences(t):
            if d == 33:  # I/II
                x, y = F(t, 2), F(1)
                outer, slope = (81 + 2*t)*x, 81 + 2*t
            else:        # II/III
                x, y = F(3), F(t, 2)
                outer, slope = 93*x - (6-3*t)*y, 99 - 3*t
            norm = 4*x*x + 6*y*y
            return (39*norm - 39**2, 87*x - 6*(x+y) + 39 - outer,
                    87 + 4*x - 6*y - slope)
        for j in range(3):
            assert on_surd(lambda t: differences(t)[j], d) == (0, 0)

    # Normalize Delta=1. D=4 delta^2+6(1-delta)^2 and D''=20.
    # 2 D D'' - (D')^2 = 96, so (sqrt(D))'' = 24 / D^(3/2).
    for t in (-1, 0, 1):
        rad = 4*t*t + 6*(1-t)**2
        assert 2*rad*20 - (20*t-12)**2 == 4*24
    # III/IV: put delta = Delta = 1. Slopes differ by 3 sqrt(2).
    for t in (-1, 0, 1):
        # With delta=t, Delta=1 the IV-III difference factors as 3 sqrt(2)(t-1).
        assert on_surd(lambda r: 93*t + 6*(t-1) - (93*t - (6-3*r)*(1-t)), 2) == (0, 3*(t-1))
    assert 4*33 < (93-81)**2 and 9*2 < (99-93)**2
    print("Joins: C1 at delta_0 and delta_1. Strictly convex on II.")
    print("At Delta: continuous, derivative jump 3 sqrt(2).")
    print("b'(delta) = d(2c)/d(delta), dc/d(delta) = b'/2, dlambda/dc = -2/b'.")
    for name, deriv in (("I", 81 + 2*sqrt(33)), ("III", 99 - 3*sqrt(2)), ("IV", 99)):
        print(f"{name:>3} (rounded): b'={deriv:.9f}, dc/d(delta)={deriv/2:.9f}, "
              f"dlambda/dc={-2/deriv:.9f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("This verifier needs assertions enabled.")
    counts = verify_periods()
    verify_ranges()
    verify_costs(counts)
    verify_joins()
