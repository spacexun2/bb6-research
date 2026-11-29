"""Check the extremum cases in the C21 valuation proof using exact rationals."""

from collections import Counter
from fractions import Fraction
from itertools import product

from phase_basis import autocorrelations, spectral_exponents


def row_echelon(equations):
    """Echelon reduction of rows [linear coefficients, right-hand side]."""
    basis = []
    for equation in equations:
        row = reduce_row(equation, basis)
        pivot = next((i for i, value in enumerate(row[:-1]) if value), None)
        if pivot is None:
            if row[-1]:
                return None  # Inconsistent equality 0 = a nonzero constant.
            continue
        basis.append((pivot, tuple(value / row[pivot] for value in row)))
    return basis


def reduce_row(row, basis):
    row = tuple(map(Fraction, row))
    for pivot, equation in basis:
        factor = row[pivot]
        if factor:
            row = tuple(value - factor * term for value, term in zip(row, equation))
    return row


def strict_inequalities(labels, spectra):
    """Rows for LHS < RHS, with min = -a, max = 1 and a > 0."""
    yield (0, 0, 0, 0, 0, -1, 0)
    for label, vector in zip(labels, spectra):
        if label == 0:
            yield (*vector, 0, 1)  # w_j < 1
            yield (*(-value for value in vector), -1, 0)  # -w_j - a < 0


def main():
    n = 21
    minimal, exponents = spectral_exponents(n)
    assert minimal == (1, -8, 8, 6, -6, -1, 1)
    assert exponents[0] == (2, 0, 0, 0, 0, 0)
    assert exponents[7] == (-1, 0, 0, 0, 0, 0)
    assert all(sum(column) == 0 for column in zip(*exponents))
    representatives = (1, 2, 3, 4, 5, 6, 8, 9, 10)
    spectra = [exponents[j][1:] for j in representatives]
    stats = Counter()

    for labels in product((-1, 0, 1), repeat=len(representatives)):
        if -1 not in labels or 1 not in labels:
            continue
        stats["both extrema present"] += 1
        low = {k for j, label in zip(representatives, labels) if label == -1 for k in (j, n - j)}
        high = {k for j, label in zip(representatives, labels) if label == 1 for k in (j, n - j)}
        # Count all ordered low-to-high pairs at each shift in the full cycle.
        if any(sum((j + shift) % n in high for j in low) == 1 for shift in range(1, 11)):
            continue
        stats["no unique extremal pair"] += 1

        equations = [
            (*vector, int(label == -1), int(label == 1))
            for label, vector in zip(labels, spectra)
            if label
        ]
        basis = row_echelon(equations)
        if basis is None:
            stats["inconsistent extrema equations"] += 1
            continue
        reduced = (reduce_row(row, basis) for row in strict_inequalities(labels, spectra))
        if any(not any(row[:-1]) and row[-1] <= 0 for row in reduced):
            stats["impossible strict inequalities"] += 1
            continue
        raise AssertionError(f"Unresolved extremum case: {labels}")

    assert list(stats.values()) == [18660, 1570, 1442, 128], stats
    for case, count in stats.items():
        print(f"{case}: {count}")

    # The extremum/tie argument for arbitrary valuations needs a further idea.
    # These weights pass the tied-minimum tests when w_0 and w_7 can be nonzero.
    unrestricted = (-1, -2, -1, -7, -1, -27)
    _, equations = autocorrelations(n)
    for equation in equations:
        weights = [
            sum(a * b for a, b in zip(term, unrestricted))
            for term, count in equation.items()
            for _ in range(count)
        ]
        assert weights.count(min(weights)) >= 2
    print("No nonzero weights when v(e^(it)) = 0. Unrestricted tie witness checked.")


if __name__ == "__main__":
    main()
