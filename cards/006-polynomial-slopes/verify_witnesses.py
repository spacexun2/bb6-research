"""Verify finite ghost witnesses and a rational enclosure of the fifth-order gap."""

from collections import Counter
from fractions import Fraction
from math import log


def multiply(poly, factor):
    result = Counter()
    for (x, y), coefficient in poly.items():
        for (shift_x, shift_y), weight in factor.items():
            result[x + shift_x, y + shift_y] += coefficient * weight
    return {point: value for point, value in result.items() if value}


def verify_ghost(slopes, factors, budget):
    polynomial = {(0, 0): 1}
    for factor, power in factors:
        for _ in range(power):
            polynomial = multiply(polynomial, {(0, y): c for y, c in enumerate(factor) if c})
    used = max(y for _, y in polynomial)
    assert used <= budget

    for slope in slopes:
        polynomial = multiply(polynomial, {(0, 0): 1, (1, slope): -1})
    assert polynomial
    assert min(x for x, _ in polynomial) == 0
    assert max(x for x, _ in polynomial) == len(slopes)
    assert min(y for _, y in polynomial) >= 0
    assert max(y for _, y in polynomial) <= sum(slopes) + budget

    for slope in slopes:
        lines = Counter()
        for (x, y), value in polynomial.items():
            lines[y - slope * x] += value
        assert all(value == 0 for value in lines.values())

    mass = sum(abs(value) for value in polynomial.values())
    assert mass == 2 * sum(value for value in polynomial.values() if value > 0)
    return used, mass


def explicit_multiplier(m, s, budget):
    power = 1
    while m ** (s * power) < 2 ** (2 * m):
        power += 1
    # The logarithm is only used to identify the cutoff for these small m.
    cutoff = int(log(m) ** (1 / 3))
    factors = []
    for k in range(1, cutoff + 1):
        if power * k * (k + 1) // 2 > budget:
            break
        factors.append(((1,) + (0,) * (k - 1) + (-1,), power))
    return factors


def fifth_order_peaks():
    root_low = Fraction(22360679, 10**7)
    root_high = Fraction(22360680, 10**7)
    assert root_low**2 < 5 < root_high**2

    squared_maxima = []
    for low, high in (
        ((root_low - 1) / 4, (root_high - 1) / 4),
        (-(root_high + 1) / 4, -(root_low + 1) / 4),
    ):
        assert -1 < low < high < 1
        endpoint = (64 * (1 + low)**4, 64 * (1 + high)**4)
        interior = (
            Fraction(8192, 3125) * (1 - high)**5,
            Fraction(8192, 3125) * (1 - low)**5,
        )
        squared_maxima.append((max(endpoint[0], interior[0]), max(endpoint[1], interior[1])))

    higher, lower = squared_maxima
    assert higher[0] > lower[1] > lower[0] > 1
    return [log(float((low + high) / 2)) / 10 for low, high in squared_maxima]


if __name__ == "__main__":
    high_peak, low_peak = fifth_order_peaks()
    print(f"order 5: higher={high_peak:.9f}, lower={low_peak:.9f}")
    for m, s, budget in ((8, 2, 0), (8, 2, 5), (12, 2, 10), (9, 3, 6)):
        multiplier = explicit_multiplier(m, s, budget)
        used, mass = verify_ghost(tuple(j**s for j in range(m)), multiplier, budget)
        print(f"explicit construction: m={m}, s={s}, budget={budget}, degree={used}, mass={mass}")

    chosen_powers = (((-1, 1), 1), ((1, 1, 1, 1, 1), 1))
    used, mass = verify_ghost(tuple(j**2 for j in range(12)), chosen_powers, 5)
    assert mass < 2**12
    print(f"mixed cyclotomic witness: m=12, s=2, budget=5, degree={used}, mass={mass}")
