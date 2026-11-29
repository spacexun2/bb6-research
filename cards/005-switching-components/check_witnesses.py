"""Exact finite checks for the constructions in the written proof."""

from collections import Counter
from math import ceil, floor, log


def multiply_step(poly, x_step, y_step, sign=-1):
    """Multiply by 1 + sign * X**x_step * Y**y_step."""
    result = poly.copy()
    for (x, y), coefficient in poly.items():
        result[x + x_step, y + y_step] += sign * coefficient
    return Counter({point: value for point, value in result.items() if value})


def switching_product(m):
    poly = Counter({(0, 0): 1})
    for slope in range(m):
        poly = multiply_step(poly, 1, slope)
    return poly


def witness_mass(poly, m, extra_span):
    assert poly and min(x for x, _ in poly) == 0
    assert max(x for x, _ in poly) == m
    assert min(y for _, y in poly) == 0
    assert max(y for _, y in poly) == m * (m - 1) // 2 + extra_span
    for slope in range(m):
        line_sums = Counter()
        for (x, y), coefficient in poly.items():
            line_sums[y - slope * x] += coefficient
        assert all(value == 0 for value in line_sums.values())
    return sum(abs(value) for value in poly.values())


def main():
    small = multiply_step(switching_product(4), 0, 1)
    assert witness_mass(small, 4, 1) == 12
    print("m=4, extra span=1, mass=12")

    examples = (
        (12, 186, 10628),
        (24, 5556, 10087452),
        (48, 3416096, 5022991905192),
    )
    for m, expected_finite_mass, expected_growing_mass in examples:
        base = switching_product(m)
        assert witness_mass(base, m, 0) == 2**m

        # At alpha=log(2)/3 only q=1,2 are active. Reversing the sign
        # of Phi_1 changes only the overall sign of the witness.
        q1 = ceil(2 * log(2) * m / (3 * log(m)))
        q2 = ceil(log(2) * m / (6 * log(m)))
        finite = base
        for _ in range(q1):
            finite = multiply_step(finite, 0, 1)
        for _ in range(q2):
            finite = multiply_step(finite, 0, 1, sign=1)
        mass = witness_mass(finite, m, q1 + q2)
        assert mass == expected_finite_mass
        print(f"m={m}, two root orders, extra span={q1 + q2}, mass={mass}")

        # Subexponential construction for the stated o(m) extra span.
        slack = ceil(m / log(m)**(1 / 3))
        power = ceil(2 * m * log(2) / log(m))
        cutoff = max(
            k for k in range(floor(log(m)**(1 / 3)) + 1)
            if power * k * (k + 1) // 2 <= slack
        )
        growing = base
        for k in range(1, cutoff + 1):
            for _ in range(power):
                growing = multiply_step(growing, 0, k)
        degree = power * cutoff * (cutoff + 1) // 2
        mass = witness_mass(growing, m, degree)
        assert mass == expected_growing_mass
        print(f"m={m}, growing cutoff={cutoff}, extra span={degree}, mass={mass}")


if __name__ == "__main__":
    main()
