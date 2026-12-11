"""Rectangular rook graphs: exact small elimination DP and literal tree checks."""

from functools import lru_cache
from itertools import combinations
from math import factorial

from search import graph, pin_one_cpu, reached


def frontier(m, n, cells):
    """Entry p-1 gives the largest number of columns common to p rows."""
    masks = [0] * m
    for i, j in cells:
        masks[i] |= 1 << j
    result = []
    for p in range(1, m + 1):
        best = 0
        for selected in combinations(masks, p):
            common = (1 << n) - 1
            for mask in selected:
                common &= mask
            best = max(best, common.bit_count())
        result.append(best)
    return tuple(result)


def claim(m, n, p, q):
    if p == 1 or q == 1:
        return p <= m and q <= n
    r, c = p - 1, q - 1
    return m > 2*r and n > 2*c and (m > 3*r or n > 3*c)


def exact_minima(m, n):
    """For each fixed height, minimize the peak width over ALL cell orders."""
    count = m*n
    full = (1 << count) - 1
    cell = [divmod(v, n) for v in range(count)]
    neighbors = []
    for i, j in cell:
        neighbors.append(sum(1 << v for v, (a, b) in enumerate(cell)
                             if (a == i) != (b == j)))

    @lru_cache(maxsize=None)
    def bag_profile(mask):
        return frontier(m, n, [x for v, x in enumerate(cell) if mask >> v & 1])

    values = [None] * (full + 1)
    values[full] = (0,) * m
    for deleted in range(full - 1, -1, -1):
        best = [n] * m
        available = full ^ deleted
        while available:
            bit = available & -available
            available ^= bit
            # The interior of each allowed path consists of deleted cells.
            seen = bit | neighbors[bit.bit_length() - 1]
            pending = seen & deleted
            while pending:
                step = pending & -pending
                pending ^= step
                new = neighbors[step.bit_length() - 1] & ~seen
                seen |= new
                pending |= new & deleted
            local = bag_profile(seen & ~deleted)
            suffix = values[deleted | bit]
            for i in range(m):
                best[i] = min(best[i], max(local[i], suffix[i]))
        values[deleted] = tuple(best)
    return values[0]


def inspect(m, n, edges, bags):
    """Check all tree-decomposition axioms directly, then score every bag."""
    adj = graph(edges, len(bags))
    positions = {(i, j): set() for i in range(m) for j in range(n)}
    for index, bag in enumerate(bags):
        for cell in bag:
            positions[cell].add(index)
    for (i, j), nodes in positions.items():
        if not nodes or reached(adj, min(nodes), nodes) != nodes:
            raise ValueError("coverage or connectedness")
        if any(not (nodes & positions[i, k]) for k in range(j)):
            raise ValueError("row edge")
        if any(not (nodes & positions[k, j]) for k in range(i)):
            raise ValueError("column edge")
    return tuple(max(widths) for widths in zip(*(frontier(m, n, bag) for bag in bags)))


def constructions(m, n):
    cells = {(i, j) for i in range(m) for j in range(n)}
    rows = [{(i, j) for i, j in cells if (i < m//2 and j >= k)
             or (i >= m//2 and j <= k)} for k in range(n)]
    cols = [{(i, j) for i, j in cells if (j < n//2 and i >= k)
             or (j >= n//2 and i <= k)} for k in range(m)]
    center = {(i, j) for i, j in cells if i % 3 != j % 3}
    leaves = [{(i, j) for i, j in cells if i % 3 == k or j % 3 == k}
              for k in range(3)]
    yield "row split", [(i, i+1) for i in range(n-1)], rows
    yield "column split", [(i, i+1) for i in range(m-1)], cols
    yield "star", [(0, i) for i in range(1, 4)], [center, *leaves]


def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    pin_one_cpu()
    boards = states = orders = pairs = 0
    for m in range(1, 5):
        for n in range(m, min(8, 16//m) + 1):
            result = exact_minima(m, n)
            for p, width in enumerate(result, 1):
                for q in range(1, n+1):
                    assert (width >= q) == claim(m, n, p, q), (m, n, p, q, width)
                    assert claim(m, n, p, q) == claim(n, m, q, p)
                    pairs += 1
            boards += 1
            orders += factorial(m*n)
            states += 2**(m*n)
            print(f"DP {m}x{n} guaranteed widths by height: {result}")
    print(f"boards={boards} states={states} orders_represented={orders} thresholds={pairs}")

    bag_count = ruled_out = guaranteed = 0
    for m in range(1, 10):
        for n in range(1, 10):
            profiles = {}
            for label, edges, bags in constructions(m, n):
                profiles[label] = inspect(m, n, edges, bags)
                bag_count += len(bags)
            for p in range(2, m+1):
                for q in range(2, n+1):
                    if claim(m, n, p, q):
                        assert all(v[p-1] >= q for v in profiles.values())
                        guaranteed += 1
                    else:
                        label = ("row split" if m <= 2*(p-1) else
                                 "column split" if n <= 2*(q-1) else "star")
                        assert profiles[label][p-1] < q, (m, n, p, q, label)
                        ruled_out += 1
    print(f"literal trees=243 bags={bag_count} positive={guaranteed} negative={ruled_out}")

    # Boundaries m=2r, n=2c and (m,n)=(3r,3c), then a positive neighbor.
    for m, n in [(4, 7), (7, 4), (6, 6), (6, 7)]:
        widths = [inspect(m, n, edges, bags)[2] for _, edges, bags in constructions(m, n)]
        print(f"3x3 test in {m}x{n}: row split, column split, star widths={widths}")
    _, edges, bags = next(constructions(3, 4))
    bags[0].remove((0, 0))
    try:
        inspect(3, 4, edges, bags)
    except ValueError as exc:
        print(f"damaged decomposition rejected: {exc}")
    else:
        raise AssertionError("invalid decomposition accepted")


if __name__ == "__main__":
    main()
