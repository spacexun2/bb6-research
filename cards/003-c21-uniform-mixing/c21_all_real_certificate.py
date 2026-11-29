"""Exhaust and rule out the normalized C21 weights with v(e^(it)) = 1."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, product

from c21_valuation_certificate import reduce_row, row_echelon
from phase_basis import autocorrelations, spectral_exponents


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def extrema_candidates(spectra, stats):
    size = len(spectra)
    representatives = spectra[:size // 2 + 1]
    masks = [(1 << j) | (1 << (-j % size)) for j in range(len(representatives))]
    labels_by_index = [(-1, 0, 1)] * len(representatives)
    labels_by_index[0] = (0, 1)  # w_0 = 2 > w_7 = -1.
    labels_by_index[7] = (-1, 0)

    for labels in product(*labels_by_index):
        if -1 not in labels or 1 not in labels:
            continue
        stats["assignments with both extrema"] += 1
        low = sum(mask for mask, label in zip(masks, labels) if label == -1)
        high = sum(mask for mask, label in zip(masks, labels) if label == 1)
        # Bit j of the rotated high mask means j+s is in the high set.
        if any(
            (low & ((high >> s) | (high << (size - s)))).bit_count() == 1
            for s in range(1, len(representatives))
        ):
            continue
        stats["pass full-cycle pair counts"] += 1

        # Unknowns are v_1,...,v_5, low_value, high_value.
        equations = []
        inequalities = []
        for (constant, *linear), label in zip(representatives, labels):
            if label:
                equations.append((*linear, -int(label == -1), -int(label == 1), -constant))
            else:
                inequalities.append((*linear, 0, -1, -constant))
                inequalities.append((*(-a for a in linear), 1, 0, constant))

        basis = row_echelon(equations)
        if basis is None:
            stats["inconsistent equalities"] += 1
            continue
        reduced = [reduce_row(row, basis) for row in inequalities]
        if any(not any(row[:-1]) and row[-1] <= 0 for row in reduced):
            stats["false constant strict bounds"] += 1
            continue

        if len(basis) < 7:
            # All surviving non-full-rank cases have one free variable.
            assert len(basis) == 6, (labels, len(basis))
            free, = set(range(7)) - {pivot for pivot, _ in basis}
            lower = [row[-1] / row[free] for row in reduced if row[free] < 0]
            upper = [row[-1] / row[free] for row in reduced if row[free] > 0]
            assert lower and upper and max(lower) >= min(upper), labels
            stats["empty one-variable open intervals"] += 1
            continue

        solution = [0] * 7
        for pivot, row in reversed(basis):
            solution[pivot] = row[-1] - dot(row[:-1], solution)
        assert all(dot(row[:-1], solution) == row[-1] for row in equations)
        assert all(dot(row[:-1], solution) < row[-1] for row in inequalities)
        weights = (1, *solution[:5])
        low_value, high_value = solution[-2:]
        values = [dot(row, weights) for row in representatives]
        assert low_value == min(values) < max(values) == high_value
        assert tuple(-1 if a == low_value else 1 if a == high_value else 0 for a in values) == labels
        stats["feasible singleton weights"] += 1
        yield weights


def lowest_terms(polynomial, weights):
    levels = {term: dot(term, weights) for term, count in polynomial.items() if count}
    minimum = min(levels.values())
    return minimum, {term: polynomial[term] for term, level in levels.items() if level == minimum}


def translate(polynomial, offset):
    return {tuple(a + b for a, b in zip(term, offset)): count for term, count in polynomial.items()}


def subtraction_certificate(equations, faces, weights):
    for (i, first), (j, second) in combinations(enumerate(faces), 2):
        for a, b in product(sorted(first), sorted(second)):
            offset = tuple(x - y for x, y in zip(a, b))
            difference = Counter(first)
            difference.subtract(translate(second, offset))
            remaining = {term: count for term, count in difference.items() if count}
            if len(remaining) == 1:
                full = equations[i].copy()
                full.subtract(translate(equations[j], offset))
                minimum, actual = lowest_terms(full, weights)
                assert actual == remaining
                term, = remaining
                return i + 1, j + 1, offset, term, remaining[term], minimum
    raise AssertionError(f"Unresolved lowest-term system at {weights}")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--supports", action="store_true", help="print all tied exponents at each shift")
    args = parser.parse_args()
    minimal, spectra = spectral_exponents(21)
    _, equations = autocorrelations(21)
    assert minimal == (1, -8, 8, 6, -6, -1, 1)
    assert spectra[0] == (2, 0, 0, 0, 0, 0) and spectra[7] == (-1, 0, 0, 0, 0, 0)
    assert all(len(equation) == 21 and set(equation.values()) == {1} for equation in equations)
    stats = Counter()
    candidates = sorted(extrema_candidates(spectra, stats))
    assert len(set(candidates)) == 6
    assert stats == {
        "assignments with both extrema": 76685,
        "pass full-cycle pair counts": 13371,
        "inconsistent equalities": 12021,
        "false constant strict bounds": 1296,
        "empty one-variable open intervals": 48,
        "feasible singleton weights": 6,
    }, stats
    for step, count in stats.items():
        print(f"{step}: {count}")

    for number, weights in enumerate(candidates, 1):
        lowest = [lowest_terms(equation, weights) for equation in equations]
        assert all(len(terms) >= 2 for _, terms in lowest)
        faces = [terms for _, terms in lowest]
        i, j, offset, term, coefficient, minimum = subtraction_certificate(equations, faces, weights)
        print(f"{number}: v = ({', '.join(map(str, weights))})")
        print(f"   tied term counts: {tuple(map(len, faces))}")
        print(f"   S{i} - X^{offset} S{j}: unique lowest term {coefficient:+d} X^{term}, weight {minimum}")
        if args.supports:
            for shift, (level, terms) in enumerate(lowest, 1):
                print(f"   S{shift}, weight {level}: {sorted(terms)}")
    print("All normalized lowest-term systems are excluded.")


if __name__ == "__main__":
    main()
