"""Build exact Laurent autocorrelation equations for an odd cycle."""

from collections import Counter


def dickson_polynomials(limit):
    # Coefficients are in ascending degree order.
    polynomials = [(2,), (0, 1)]
    for _ in range(2, limit + 1):
        current = [0, *polynomials[-1]]
        for power, coefficient in enumerate(polynomials[-2]):
            current[power] -= coefficient
        polynomials.append(tuple(current))
    return polynomials


def divide_monic(dividend, divisor):
    remainder = list(dividend)
    degree = len(divisor) - 1
    quotient = [0] * max(0, len(dividend) - degree)
    for power in range(len(quotient) - 1, -1, -1):
        coefficient = remainder[power + degree]
        quotient[power] = coefficient
        for offset, term in enumerate(divisor):
            remainder[power + offset] -= coefficient * term
    return tuple(quotient), tuple(remainder[:degree])


def real_cyclotomic(n, dickson):
    factors = {}
    for divisor in range(3, n + 1, 2):
        if n % divisor:
            continue
        polynomial = [1] + [0] * ((divisor - 1) // 2)
        for index in range(1, len(polynomial)):
            for power, term in enumerate(dickson[index]):
                polynomial[power] += term
        for previous_divisor, factor in factors.items():
            if divisor % previous_divisor == 0:
                polynomial, remainder = divide_monic(polynomial, factor)
                assert not any(remainder)
        factors[divisor] = polynomial
    return factors[n]


def spectral_exponents(n):
    dickson = dickson_polynomials((n - 1) // 2)
    minimal = real_cyclotomic(n, dickson)
    degree = len(minimal) - 1
    representatives = []
    for polynomial in dickson:
        _, remainder = divide_monic(polynomial, minimal)
        representatives.append(remainder + (0,) * (degree - len(remainder)))
    exponents = [representatives[min(j, n - j)] for j in range(n)]
    return minimal, exponents


def autocorrelations(n):
    minimal, exponents = spectral_exponents(n)
    equations = []
    for shift in range(1, (n + 1) // 2):
        equation = Counter(
            tuple(a - b for a, b in zip(exponents[j], exponents[(j + shift) % n]))
            for j in range(n)
        )
        assert sum(equation.values()) == n
        assert all(equation[tuple(-a for a in term)] == count for term, count in equation.items())
        equations.append(equation)
    return minimal, equations


if __name__ == "__main__":
    for length in (9, 15, 21):
        polynomial, system = autocorrelations(length)
        print(f"C{length}: minimal polynomial coefficients {polynomial}")
        print(f"  {len(system)} shifts, term counts {[len(row) for row in system]}")
