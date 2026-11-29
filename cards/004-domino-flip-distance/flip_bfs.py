"""Enumerate actual domino tilings and find distances by graph BFS."""

import argparse
from collections import Counter, deque


def tilings(width):
    cells = frozenset((row, col) for row in range(4) for col in range(width))

    def fill(remaining):
        if not remaining:
            yield frozenset()
            return
        row, col = min(remaining)
        for other in ((row + 1, col), (row, col + 1)):
            if other in remaining:
                domino = ((row, col), other)
                for tail in fill(remaining.difference(domino)):
                    yield tail | {domino}

    return list(fill(cells))


def distance_histogram(width):
    boards = tilings(width)
    index = {board: i for i, board in enumerate(boards)}
    squares = []
    for row in range(3):
        for col in range(width - 1):
            a, b = (row, col), (row, col + 1)
            c, d = (row + 1, col), (row + 1, col + 1)
            squares.append((frozenset(((a, b), (c, d))), frozenset(((a, c), (b, d)))))

    neighbors = []
    for board in boards:
        row = []
        for horizontal, vertical in squares:
            if horizontal <= board:
                row.append(index[(board - horizontal) | vertical])
            elif vertical <= board:
                row.append(index[(board - vertical) | horizontal])
        neighbors.append(row)

    histogram = Counter()
    for start in range(len(boards)):
        distances = {start: 0}
        pending = deque([start])
        while pending:
            vertex = pending.popleft()
            for neighbor in neighbors[vertex]:
                if neighbor not in distances:
                    distances[neighbor] = distances[vertex] + 1
                    pending.append(neighbor)
        assert len(distances) == len(boards)
        histogram.update(distances.values())
    return len(boards), dict(sorted(histogram.items()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("max_width", type=int, nargs="?", default=4)
    args = parser.parse_args()
    for width in range(1, args.max_width + 1):
        count, histogram = distance_histogram(width)
        print(f"n={width}: {count} tilings, ordered-pair histogram {histogram}")
