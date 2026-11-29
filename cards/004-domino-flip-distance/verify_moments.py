"""Exact flip-distance moments on 4-by-n domino strips and a small BFS check."""

from collections import Counter
from itertools import product

from sympy import CRootOf, Poly, QQ, symbols
from sympy.polys.matrices import DomainMatrix

from flip_bfs import distance_histogram


MASKS = (0, 3, 6, 9, 12, 15)
PAIRS = tuple(product(MASKS, repeat=2))


def compatible(left, right):
    """The unclaimed rows must be a union of even consecutive runs."""
    if left & right:
        return False
    occupied = left | right
    run = 0
    for row in range(5):
        if row < 4 and not (occupied & (1 << row)):
            run += 1
        else:
            if run % 2:
                return False
            run = 0
    return True


def cut_height(mask):
    level = 0
    profile = []
    for row in range(3):
        level += (-1) ** row * ((mask >> row) & 1)
        profile.append(level)
    return profile


def cut_distance(pair):
    return sum(abs(a - b) for a, b in zip(*map(cut_height, pair), strict=True))


def pair_graph():
    reachable = {0}
    while True:
        expanded = reachable | {
            b for a in reachable for b in range(16) if compatible(a, b)
        }
        if expanded == reachable:
            break
        reachable = expanded
    assert reachable == set(MASKS)
    return [
        [int(compatible(a, c) and compatible(b, d)) for c, d in PAIRS]
        for a, b in PAIRS
    ]


def check_histograms(edges, cost, max_width=6):
    incoming = [
        [source for source, row in enumerate(edges) if row[target]]
        for target in range(len(PAIRS))
    ]
    walks = [Counter({0: 1})] + [Counter() for _ in PAIRS[1:]]
    for width in range(1, max_width + 1):
        next_walks = [Counter() for _ in PAIRS]
        for target, predecessors in enumerate(incoming):
            for source in predecessors:
                for distance, count in walks[source].items():
                    next_walks[target][distance + cost[target]] += count
        walks = next_walks
        count, bfs = distance_histogram(width)
        assert walks[0] == bfs, (width, walks[0], bfs)
        assert sum(bfs.values()) == count**2
        print(f"n={width}: BFS agrees on all {count**2} ordered-pair counts")


def solve_exact(edges, cost):
    x = symbols("x")
    polynomial = Poly(x**4 - x**3 - 5*x**2 - x + 1, x)
    assert polynomial.is_irreducible
    root = CRootOf(polynomial, 3)
    field = QQ.algebraic_field(root)
    r = field.from_sympy(root)
    one = field.one
    size = len(PAIRS)

    def column(elements):
        return DomainMatrix([[elem] for elem in elements], (size, 1), field)

    def scalar(matrix):
        return matrix.to_list()[0][0]

    eigenvalue = r**2
    profile = [
        one, one / (r - one), one / (r**2 - one),
        r / (r**2 - one), one / (r - one), one / r,
    ]
    v = column([a * b for a, b in product(profile, repeat=2)])
    transpose = v.transpose()
    norm = scalar(transpose.matmul(v))
    adjacency = DomainMatrix.from_list(edges, field)
    assert adjacency.matmul(v) == v.scalarmul(eigenvalue)
    weighted = column([
        field.convert(k) * cell[0] for k, cell in zip(cost, v.to_list(), strict=True)
    ])
    mean = scalar(transpose.matmul(weighted)) / norm

    centered = weighted - v.scalarmul(mean)
    assert scalar(transpose.matmul(centered)) == field.zero
    inverse_system = DomainMatrix.eye(size, field).to_dense().scalarmul(eigenvalue)
    inverse_system = inverse_system - adjacency + v.matmul(transpose)
    right = adjacency.matmul(centered)
    derivative = inverse_system.lu_solve(right)
    assert scalar(transpose.matmul(derivative)) == field.zero
    assert inverse_system.matmul(derivative) == right
    variance = scalar(centered.transpose().matmul(centered + derivative.scalarmul(2))) / norm

    assert mean == 2 * (46*r**3 - 46*r**2 - 276*r + 473) / 725
    assert variance == 2 * (
        505351938*r**3 - 900604840*r**2 - 1626154850*r + 482780317
    ) / 320105625
    for name, value in (("mean", mean), ("variance", variance)):
        expression = field.to_sympy(value)
        print(f"{name} = {expression.subs(root, x).together()}")
        print(f"{name} = {expression.evalf(24)}")

    single_cut = scalar(centered.transpose().matmul(centered)) / norm
    print(f"single-cut variance = {field.to_sympy(single_cut).evalf(24)}")


if __name__ == "__main__":
    edges = pair_graph()
    costs = list(map(cut_distance, PAIRS))
    check_histograms(edges, costs)
    solve_exact(edges, costs)
