"""Certify the quadratic-period peaks used in the exact exponent formula."""

from collections import Counter
from fractions import Fraction
from math import factorial, gcd, prod


SCALE = 10**12
PI_LOWER = 3_141_592_653_589
PI_UPPER = PI_LOWER + 1
FIRST_EXCLUDED_ORDER = 128
LOW_LEVEL = Fraction(9, 20)
HIGH_LEVEL = Fraction(229, 500)
SAMPLE_DENOMINATOR = 1536

# For each active order, the peak bounds are in units of 1/100000.
# The last two entries identify a lower-bound witness (numerator, phase index).
ACTIVE = {
    1: (69314, 69316, 0, 768),
    3: (56335, 56337, 1, 440),
    4: (61396, 61399, 1, 576),
    5: (52359, 52361, 1, 768),
    7: (46137, 46140, 4, 317),
    8: (49385, 49387, 3, 320),
    12: (45631, 45633, 1, 640),
    16: (47311, 47314, 3, 899),
}


def arctangent_bounds(denominator):
    x = Fraction(1, denominator)
    lower = sum((-1)**j * x**(2 * j + 1) / (2 * j + 1) for j in range(12))
    return lower, lower + x**25 / 25


def exponential_bounds(x):
    term = total = Fraction(1)
    for n in range(1, 129):
        term *= x / n
        total += term
    assert 0 < x / 130 < Fraction(1, 2)
    return total, total + 2 * term * x / 129


def verify_constants():
    a_low, a_high = arctangent_bounds(5)
    b_low, b_high = arctangent_bounds(239)
    assert Fraction(PI_LOWER, SCALE) < 16 * a_low - 4 * b_high
    assert 16 * a_high - 4 * b_low < Fraction(PI_UPPER, SCALE)
    assert Fraction(PI_UPPER, 2 * SCALE) < Fraction(8, 5)
    assert SCALE * 8**19 < 5**19 * factorial(19)

    # The large-order Gauss bound is (log 2)/2 plus a bounded sum times sqrt(2/q).
    assert exponential_bounds(Fraction(694, 1000))[0] > 2
    assert 141**2 < 2 * 100**2 and 173**2 < 3 * 100**2
    assert Fraction(2, FIRST_EXCLUDED_ORDER) == Fraction(1, 64)
    series_bound = Fraction(1, 2) + Fraction(25, 141) + Fraction(25, 173)
    assert Fraction(347, 1000) + series_bound / 8 < LOW_LEVEL


def chord_bounds(numerator, denominator):
    """Return scaled integer bounds for |1 - exp(2 pi i numerator/denominator)|."""
    numerator %= denominator
    numerator = min(numerator, denominator - numerator)
    angle = PI_LOWER * numerator // denominator
    angle_squared = angle * angle
    term = sine = angle
    for j in range(1, 9):
        term = term * angle_squared // (SCALE**2 * (2 * j) * (2 * j + 1))
        sine += -term if j % 2 else term
    return max(0, 2 * sine - 40), min(2 * SCALE, 2 * sine + 40)


def phase_classes(q):
    units = {a for a in range(q) if gcd(a, q) == 1}
    signed_squares = {sign * a * a % q for a in units for sign in (-1, 1)}
    unseen = units.copy()
    representatives = []
    while unseen:
        a = min(unseen)
        representatives.append(a)
        unseen.difference_update(a * s % q for s in signed_squares)
    return representatives, len(signed_squares), len(units)


def square_residues(q, a):
    return Counter(a * j * j % q for j in range(q))


def verify_lower(q, a, phase, level):
    assert gcd(a, q) == 1
    _, exponential_upper = exponential_bounds(q * level)
    factors = square_residues(q, a)
    product_lower = prod(
        chord_bounds(phase * q + residue * SAMPLE_DENOMINATOR, q * SAMPLE_DENOMINATOR)[0]**count
        for residue, count in factors.items()
    )
    assert product_lower > exponential_upper * SCALE**q, (q, a, phase, level)


def verify_upper(q, a, level):
    exponential_lower, _ = exponential_bounds(q * level)
    limit = int(exponential_lower * SCALE**q)
    factors = square_residues(q, a)
    # (index, cells) covers the closed interval [index/cells, (index+1)/cells].
    pending = [(0, 1)]
    finest = 1
    while pending:
        index, cells = pending.pop()
        finest = max(finest, cells)
        radius = (PI_UPPER + cells - 1) // cells
        center = (2 * index + 1) * q
        denominator = 2 * cells * q
        upper = prod(
            min(2 * SCALE, chord_bounds(center + 2 * cells * residue, denominator)[1] + radius)**count
            for residue, count in factors.items()
        )
        if upper >= limit:
            assert cells < 2**22, (q, a, level, index)
            pending.extend(((2 * index, 2 * cells), (2 * index + 1, 2 * cells)))
    return finest


def verify():
    verify_constants()
    finest = checked_classes = 0
    bounds = {}
    for q in range(1, FIRST_EXCLUDED_ORDER):
        representatives, class_size, totient = phase_classes(q)
        checked_classes += len(representatives)
        if q in ACTIVE:
            lo, hi, numerator, phase = ACTIVE[q]
            lo, upper_level = Fraction(lo, 100000), Fraction(hi, 100000)
            assert 2 * class_size >= totient
            assert lo > LOW_LEVEL
            if q == 12:
                assert upper_level < HIGH_LEVEL
            else:
                assert lo > HIGH_LEVEL
            verify_lower(q, numerator, phase, lo)
            bounds[q] = lo, upper_level, totient
        else:
            upper_level = LOW_LEVEL
        for a in representatives:
            finest = max(finest, verify_upper(q, a, upper_level))

    # The other pair of primitive fifth roots is conjugate to numerator 2.
    low_fifth = Fraction(39275, 100000)
    verify_lower(5, 2, 215, low_fifth)
    assert (bounds[5][0] + low_fifth) / 2 > HIGH_LEVEL

    print(f"Certified all 127 small orders ({checked_classes} phase classes); finest grid 1/{finest}.")
    for q, (lo, hi, totient) in bounds.items():
        print(f"q={q:2}, phi={totient}, {float(lo):.5f} < A_q < {float(hi):.5f}")

    break_low, break_high, _ = bounds[12]
    for name, lo, hi in (
        ("first budget", HIGH_LEVEL, HIGH_LEVEL),
        ("break budget", break_low, break_high),
        ("last budget", LOW_LEVEL, LOW_LEVEL),
    ):
        c_low = sum(n * max(0, a - hi) / 2 for a, _, n in bounds.values())
        c_high = sum(n * max(0, b - lo) / 2 for _, b, n in bounds.values())
        print(f"{name}: {float(c_low):.6f} < c < {float(c_high):.6f}")


if __name__ == "__main__":
    verify()
