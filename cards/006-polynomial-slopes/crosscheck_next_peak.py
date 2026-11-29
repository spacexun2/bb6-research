"""Independent stationary-point certificate, adapted from the 006 public crosscheck."""

from collections import Counter
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from math import factorial, gcd, pi, prod, tan
import sys


SCALE = 10**24
GRID = 2**44
PI_FLOOR = 3141592653589793238462643
PEAK_INTERVALS = {
    1: (69314, 69316), 3: (56335, 56337), 4: (61396, 61399),
    5: (52359, 52361), 7: (46137, 46140), 8: (49385, 49387),
    11: (39810, 39812), 12: (45631, 45633), 13: (42093, 42095),
    15: (38584, 38586), 16: (47311, 47314), 20: (40644, 40646),
    24: (41587, 41590), 48: (36898, 36899),
}
WINNERS = {24: {5, 7, 17, 19}, 48: {11, 13, 35, 37}}


def atan_interval(denominator):
    lower = sum(
        (-1)**i * Fraction(1, (2*i+1)*denominator**(2*i+1))
        for i in range(50)
    )
    return lower, lower + Fraction(1, 101*denominator**101)


def check_constants():
    # arctan(1/2) + arctan(1/3) = pi/4.
    a, b = atan_interval(2), atan_interval(3)
    assert Fraction(PI_FLOOR, SCALE) < 4*(a[0]+b[0])
    assert 4*(a[1]+b[1]) < Fraction(PI_FLOOR+1, SCALE)
    assert Fraction(PI_FLOOR+1, 2*SCALE) < Fraction(8, 5)
    for n in (36, 37):
        assert SCALE * Fraction(8, 5)**n / factorial(n) < 1

    # Same Gauss inequality, independently sharpen its geometric tail after k=4.
    x = Fraction(288, 1000)
    assert 1 + x + x**2/2 + x**3/6 > Fraction(4, 3)
    assert Fraction(2, 176) < Fraction(107, 1000)**2
    for n, lower in ((2, 141), (3, 173), (5, 223)):
        assert Fraction(lower, 100)**2 < n
    rho = Fraction(3, 4)
    series = (
        rho + rho**2 * Fraction(100, 141) + rho**3 * Fraction(100, 173)
        + rho**4/2 + rho**5/(1-rho) * Fraction(100, 223)
    )
    assert Fraction(144, 1000) + Fraction(107, 1000)*series < Fraction(356, 1000)


def folded_sincos(numerator, denominator):
    """Scale sin and cos of pi*numerator/denominator, for angles in [0, pi/2]."""
    x = PI_FLOOR * numerator // denominator
    x2 = x*x
    sine_term = sine = x
    cosine_term = cosine = SCALE
    # After the first recurrence the ratios are below 1/2, so each term
    # loses <2 units. Add <2 units of angle error and <1 of truncation error.
    for k in range(1, 18):
        sine_term = sine_term*x2 // (SCALE**2 * (2*k)*(2*k+1))
        cosine_term = cosine_term*x2 // (SCALE**2 * (2*k-1)*(2*k))
        sign = (-1)**k
        sine += sign*sine_term
        cosine += sign*cosine_term
    return max(0, sine-40), min(SCALE, sine+40), cosine-40, cosine+40


def at(q, histogram, phase_index):
    denominator = q * GRID
    for residue, weight in histogram:
        v = (phase_index*q + residue*GRID) % denominator
        folded = min(v, denominator-v)
        sl, sh, cl, ch = folded_sincos(folded, denominator)
        if 2*v > denominator:
            cl, ch = -ch, -cl
        yield v, weight, sl, sh, cl, ch


def cotangent_bounds(q, histogram, phase_index):
    lower = upper = 0
    for _, weight, sl, sh, cl, ch in at(q, histogram, phase_index):
        assert sl > 0
        lower += weight * (cl*SCALE // (sh if cl >= 0 else sl))
        upper -= weight * (-ch*SCALE // (sl if ch >= 0 else sh))
    return lower, upper


def stationary_bracket(q, histogram, left, right):
    # Floating point proposes endpoints. Only integer checks can accept them.
    l, r = left/q, right/q
    for _ in range(44):
        midpoint = (l+r)/2
        slope = sum(w/tan(pi*((midpoint+j/q) % 1)) for j, w in histogram)
        if slope > 0:
            l = midpoint
        else:
            r = midpoint
    center = round(GRID*(l+r)/2)
    lo, hi = center-8, center+8
    assert left*GRID < lo*q < hi*q < right*GRID, (q, histogram, left, right)
    assert cotangent_bounds(q, histogram, lo)[0] > 0
    assert cotangent_bounds(q, histogram, hi)[1] < 0

    # The derivative of the cotangent sum is strictly negative on the open
    # arc. Hence this bracket contains its only maximum. Evaluate the lower
    # endpoint and independently bound each sine throughout the bracket.
    lower = upper = 1
    denominator = q*GRID
    for v, weight, sl, _, _, _ in at(q, histogram, lo):
        right_v = v + (hi-lo)*q
        assert right_v < denominator
        if 2*v <= denominator <= 2*right_v:
            sine_upper = SCALE
        else:
            folded_max = min(right_v, denominator-v)
            sine_upper = folded_sincos(folded_max, denominator)[1]
        lower *= (2*sl)**weight
        upper *= (2*sine_upper)**weight
    return lower, upper


def period_bounds(q, histogram):
    # j=0 supplies a zero at phase 0, so there is no arc across the seam.
    zeros = sorted((-r) % q for r, _ in histogram) + [q]
    assert zeros[0] == 0
    intervals = [
        stationary_bracket(q, histogram, left, right)
        for left, right in zip(zeros, zeros[1:])
    ]
    return max(lo for lo, _ in intervals), max(hi for _, hi in intervals), len(intervals)


def log_peak(q, scaled_product, upper):
    with localcontext() as ctx:
        ctx.prec = 80
        ctx.rounding = ROUND_CEILING if upper else ROUND_FLOOR
        # Decimal.ln is correctly rounded to nearest. Step out one unit,
        # then use directed subtraction and division on the log of the ratio.
        log_product = Decimal(scaled_product).ln()
        log_scale = Decimal(SCALE**q).ln()
        if upper:
            return (log_product.next_plus() - log_scale.next_minus()) / q
        return (log_product.next_minus() - log_scale.next_plus()) / q


def budget(heights, threshold, upper):
    endpoint = int(upper)
    with localcontext() as ctx:
        ctx.prec = 80
        ctx.rounding = ROUND_CEILING if upper else ROUND_FLOOR
        return sum(
            weight * max(Decimal(0), peak[endpoint] - threshold[1-endpoint]) / 2
            for peak, weight in heights.values()
        )


def display_interval(lower, upper, places):
    unit = Decimal(1).scaleb(-places)
    return (
        f"({lower.quantize(unit, rounding=ROUND_FLOOR)}, "
        f"{upper.quantize(unit, rounding=ROUND_CEILING)})"
    )


def verify():
    if sys.flags.optimize:
        raise RuntimeError("Run this certificate with assertions enabled.")
    check_constants()
    numerators = groups = arcs = 0
    heights, inactive = {}, {}
    for q in range(1, 176):
        cache, data, histograms = {}, {}, {}
        for a in range(q):
            if gcd(a, q) != 1:
                continue
            histogram = tuple(sorted(Counter(a*j*j % q for j in range(q)).items()))
            reverse = tuple(sorted(((-r) % q, w) for r, w in histogram))
            key = min(histogram, reverse)
            if key not in cache:
                cache[key] = period_bounds(q, key)
                arcs += cache[key][2]
            data[a] = cache[key][:2]
            histograms[a] = key
        numerators += len(data)
        groups += len(cache)
        lo = max(x for x, _ in data.values())
        hi = max(y for _, y in data.values())
        height = log_peak(q, lo, False), log_peak(q, hi, True)
        assert height[1] - height[0] < Decimal("1e-9")
        if q not in PEAK_INTERVALS:
            assert height[1] < Decimal(".3689"), (q, height)
            inactive[q] = height
            continue

        lower, upper = (Decimal(i).scaleb(-5) for i in PEAK_INTERVALS[q])
        assert lower < height[0] <= height[1] < upper, (q, height)
        heights[q] = height, len(data)
        if q in WINNERS:
            possible = {a for a, (_, upper) in data.items() if upper >= lo}
            assert possible == WINNERS[q]
            other = max(hi for a, (_, hi) in data.items() if a not in possible)
            other_cap = Decimal(".338" if q == 24 else ".326")
            assert log_peak(q, other, True) < other_cap
            if q == 24:
                assert Counter((12-5*j*j) % q for j in range(q)) == (
                    Counter(7*j*j % q for j in range(q))
                )
                assert {a for a in data if histograms[a] in (histograms[5], histograms[7])} == possible
                assert len(data) == 8 and len(possible) == 4
            else:
                assert {a for a in data if histograms[a] == histograms[11]} == possible
                assert len(data) == 16 and len(possible) == 4
            print(f"q={q}: winners {sorted(possible)} of {len(data)}; rest < {other_cap}")
        else:
            representative = max(data, key=lambda a: data[a][0])
            assert 2 * sum(h == histograms[representative] for h in histograms.values()) >= len(data)
            assert all(
                bound[1] < lo
                for a, bound in data.items()
                if sum(h == histograms[a] for h in histograms.values()) * 2 < len(data)
            )
        print(f"q={q:2}: high peak {display_interval(*height, 11)}")

    assert set(heights) == set(PEAK_INTERVALS)
    nearest = max(inactive, key=lambda q: inactive[q][1])
    assert inactive[nearest][0] > Decimal(".356")
    assert all(inactive[nearest][0] > peak[1] for q, peak in inactive.items() if q != nearest)
    print(f"Checked {numerators} numerators, {groups} histograms modulo sign, {arcs} arcs.")
    print(f"Highest excluded order: q={nearest}, peak {display_interval(*inactive[nearest], 11)}.")

    breaks = (None, 13, 24, 20, 11, 15, 48)
    published = ("0.773114", "1.223567", "1.332263", "1.572759",
                 "1.818919", "2.241874", "2.891129")
    for q, display in zip(breaks, published):
        threshold = (Decimal(".450"),)*2 if q is None else heights[q][0]
        others = {order: entry for order, entry in heights.items() if order != q}
        lower = budget(others, threshold, False)
        upper = budget(others, threshold, True)
        middle = Decimal(display)
        half_unit = Decimal(".0000005")
        assert middle-half_unit < lower <= upper < middle+half_unit, (q, lower, upper)
        print(f"budget at {q if q is not None else '.450'}: {display_interval(lower, upper, 15)}")
        if q == 48:
            assert Decimal("2.89112910") < lower <= upper < Decimal("2.89112911")


if __name__ == "__main__":
    verify()
