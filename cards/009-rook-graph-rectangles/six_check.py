"""Exhaust the balanced three-block tests for the six-by-six lower bound (Python 3, standard library)."""

from collections import Counter
from itertools import combinations
from math import factorial, prod


def balanced_partitions(order):
    """Group labels appear in order of first use, so blocks are unordered."""
    labels = []
    sizes = [0, 0, 0]

    def extend(used):
        if len(labels) == order:
            if used == 3:
                yield tuple(labels)
            return
        for block in range(min(used + 1, 3)):
            if sizes[block] == order // 2:
                continue
            labels.append(block)
            sizes[block] += 1
            yield from extend(max(used, block + 1))
            sizes[block] -= 1
            labels.pop()

    yield from extend(0)


def expected_counts(order):
    """Independent multinomial count for each unordered shape."""
    counts = {}
    for a in range(1, order // 2 + 1):
        for b in range(1, a + 1):
            c = order - a - b
            if 1 <= c <= b:
                shape = (a, b, c)
                internal = prod(factorial(d) for d in shape)
                symmetry = prod(factorial(k) for k in Counter(shape).values())
                counts[shape] = factorial(order) // (internal * symmetry)
    return counts


def crossing(edges, labels):
    return {(u, v) for u, v in edges if labels[u] != labels[v]}


def has_cycle(edges, order):
    """Join connected components. A redundant edge completes a cycle."""
    parent = list(range(order))

    def root(v):
        while parent[v] != v:
            v = parent[v]
        return v

    for u, v in edges:
        left, right = root(u), root(v)
        if left == right:
            return True
        parent[left] = right
    return False


def contains_square(edges):
    """Test the actual cross edges for a full 3 by 3, independently of group sizes."""
    neighbors = [set() for _ in range(6)]
    for row, col in edges:
        neighbors[row].add(col)
    return any(len(a & b & c) >= 3 for a, b, c in combinations(neighbors, 3))


def check_outer(edges, labels, model):
    if contains_square(edges):
        return 'K33'
    rows = sorted(range(6), key=labels.__getitem__)
    cols = sorted(range(6, 12), key=labels.__getitem__)
    relabeled = {(rows[i], cols[j - 6]) for i, j in model}
    if edges != relabeled:
        raise RuntimeError(f'Outer partition not covered: {labels}')
    return 'H'


def main():
    full = {(i, j + 6) for i in range(6) for j in range(6)}
    model = {(i, j) for i, j in full if i // 2 != (j - 6) // 2}
    small = {(i, j + 3) for i in range(3) for j in range(3)}
    # A balanced two-way cut in H can give four disjoint two-edge paths.
    labels = [int(i in {0, 1, 2, 8, 10, 11}) for i in range(12)]
    control = crossing(model, labels)
    if len(control) != 8 or has_cycle(control, 12):
        raise RuntimeError('Forest control failed')
    print('Control H, two blocks 6+6: 8 edges, forest')

    for order, graph, name in [(12, model, 'H'), (6, small, 'K33')]:
        counts = Counter()
        outer = Counter()
        for labels in balanced_partitions(order):
            shape = tuple(sorted(Counter(labels).values(), reverse=True))
            counts[shape] += 1
            if order == 12:
                kind = check_outer(crossing(full, labels), labels, model)
                outer[shape, kind] += 1
            if not has_cycle(crossing(graph, labels), order):
                raise RuntimeError(f'Forest in {name}: {labels}')
        if counts != expected_counts(order):
            raise RuntimeError(f'Partition count mismatch: {counts}')
        print(f'Inner graph {name}: {len(graph)} edges')
        for shape, count in sorted(counts.items(), reverse=True):
            row = f'{shape}  partitions={count}  cyclic={count}  forests=0'
            if order == 12:
                row += f'  outer_K33={outer[shape, "K33"]}  outer_H={outer[shape, "H"]}'
            print(row)
        print(f'Total {name}: {sum(counts.values())} partitions, all cyclic')
    print('PASS: all shape counts match the multinomial formula')


if __name__ == '__main__':
    main()
