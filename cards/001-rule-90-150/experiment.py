"""Exact GF(2) checks for card 001. Run with Python 3.10 or later."""

import argparse
import csv
from pathlib import Path


def lowbit(k):
    return k & -k


def rank_history(n, marks):
    """Evolve an XOR-echelon basis of the image of B^t."""
    ring_mask = (1 << n) - 1
    mark_mask = sum(1 << i for i in marks)
    basis = [1 << i for i in range(n)]
    ranks = [n]
    while True:
        pivots = [0] * n
        next_basis = []
        for vector in basis:
            left = ((vector << 1) & ring_mask) | (vector >> (n - 1))
            right = (vector >> 1) | ((vector & 1) << (n - 1))
            image = left ^ right ^ (vector & mark_mask)
            while image:
                pivot = image.bit_length() - 1
                if pivots[pivot] == 0:
                    pivots[pivot] = image
                    next_basis.append(image)
                    break
                image ^= pivots[pivot]
        ranks.append(len(next_basis))
        if ranks[-1] == ranks[-2]:
            return ranks
        basis = next_basis


def orbit_transient(n, marks):
    """Enumerate every state using the literal cell rule; only for small n."""
    def update(state):
        result = 0
        for i in range(n):
            bit = (state >> ((i - 1) % n)) ^ (state >> ((i + 1) % n))
            if i in marks:
                bit ^= state >> i
            result |= (bit & 1) << i
        return result

    successors = [update(state) for state in range(1 << n)]
    maximum = 0
    for state in range(1 << n):
        first_seen = {}
        while state not in first_seen:
            first_seen[state] = len(first_seen)
            state = successors[state]
        maximum = max(maximum, first_seen[state])
    return maximum


def poly_mul(a, b):
    """Encode a polynomial by the bitset of its nonzero coefficients."""
    if a.bit_count() < b.bit_count():
        a, b = b, a
    product = 0
    while b:
        term = lowbit(b)
        product ^= a << (term.bit_length() - 1)
        b ^= term
    return product


def matrix_mul(a, b):
    return tuple(
        tuple(poly_mul(a[i][0], b[0][j]) ^ poly_mul(a[i][1], b[1][j])
              for j in range(2))
        for i in range(2)
    )


def marked_arc_products(limit):
    """For each length, multiply the transfer steps of one marked arc."""
    arcs = [None, ((0b11, 1), (1, 0))]
    for _ in range(2, limit + 1):
        top, bottom = arcs[-1]
        next_top = ((top[0] << 1) ^ bottom[0], (top[1] << 1) ^ bottom[1])
        arcs.append((next_top, top))
    return arcs


def order(poly):
    assert poly != 0
    return lowbit(poly).bit_length() - 1


def chain_charpoly(marks, start, stop):
    """Use the open-chain continuant on the half-open interval [start, stop)."""
    previous, current = 0, 1
    for cell in range(start, stop):
        diagonal = current if cell in marks else 0
        previous, current = current, (current << 1) ^ diagonal ^ previous
    return current


def transfer_blocks(arcs, n, d):
    """Return the characteristic polynomial and the two x-primary exponents."""
    if d is None:
        matrix = arcs[n]
    else:
        matrix = matrix_mul(arcs[n - d], arcs[d])
    (a, b), (c, e) = matrix
    first = min(order(p) for p in (a ^ 1, b, c, e ^ 1) if p)
    # Each step has determinant 1. In GF(2), det(M + I) = trace(M).
    charpoly = a ^ e
    total = order(charpoly)
    assert total >= 2 * first
    return charpoly, (first, total - first)


def two_mark_prediction(n, d, charpoly):
    if n % 2 == 0:
        length = min(lowbit(d) - 1, lowbit(n) // 2)
        return length, length
    return 0, order(charpoly)


def boundary_distances(n):
    distances = {1, 2, 3, 4, n // 2 - 1, n // 2}
    for k in range(n.bit_length()):
        power = 1 << k
        distances.update((power - 1, power, power + 1))
    return sorted(d for d in distances if 1 <= d <= n // 2)


def run(output):
    dyadic = {1 << k for k in range(2, 13)}
    extra = (255, 257, 384, 510, 513, 768, 1026, 1536, 2047, 2049,
             3072, 4094, 4095, 4097, 6144, 8190, 8191, 8192, 8193)
    rank_extra = {255, 256, 257, 384, 510, 512, 513}
    arcs = marked_arc_products(max(extra))
    fib = [0, 1]
    for _ in range(2, max(extra) + 1):
        fib.append((fib[-1] << 1) ^ fib[-2])

    cases = {(n, 0) for n in range(3, 129)}
    cases.update((n, d) for n in set(range(3, 258)) | dyadic
                 for d in range(1, n // 2 + 1))
    cases.update((n, d) for n in extra for d in boundary_distances(n))

    counts = dict.fromkeys(("total", "rank", "orbits", "original_matches",
                            "original_counterexamples"), 0)
    with output.open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(("n", "markers", "distance", "rank_transient", "orbit_transient",
                         "transfer_transient", "zero_block_1", "zero_block_2",
                         "original_candidate", "rank_history"))
        for n, distance in sorted(cases):
            marks = (0, distance) if distance else (0,)
            charpoly, blocks = transfer_blocks(arcs, n, distance or None)
            continuant = chain_charpoly(marks, 0, n) ^ chain_charpoly(marks, 1, n - 1)
            assert charpoly == continuant, (n, distance, charpoly, continuant)
            if distance:
                expected_poly = (fib[n] << 1) ^ poly_mul(fib[distance], fib[n - distance])
                predicted = two_mark_prediction(n, distance, expected_poly)
                candidate = lowbit(distance) - 1
            else:
                expected_poly = (fib[n] << 1) ^ fib[n]
                candidate = lowbit(n) - 1
                predicted = 0, candidate
            assert charpoly == expected_poly, (n, distance, charpoly, expected_poly)
            assert blocks == predicted, (n, distance, blocks, predicted)
            if distance and n & (n - 1) == 0:
                assert blocks[-1] == candidate, (n, distance, blocks)

            ranks, rank_t, orbit_t = [], "", ""
            if n <= 128 or (n in rank_extra and distance in boundary_distances(n)):
                ranks = rank_history(n, marks)
                rank_t = len(ranks) - 2
                assert rank_t == blocks[-1], (n, distance, ranks, blocks)
                for t, rank in enumerate(ranks):
                    assert n - rank == sum(min(t, b) for b in blocks), (n, distance, t)
                counts["rank"] += 1
            if n <= 10:
                orbit_t = orbit_transient(n, marks)
                assert orbit_t == blocks[-1], (n, distance, orbit_t, blocks)
                counts["orbits"] += 1

            counts["total"] += 1
            key = "original_matches" if blocks[-1] == candidate else "original_counterexamples"
            counts[key] += 1
            writer.writerow((n, len(marks), distance or "", rank_t, orbit_t, blocks[-1],
                             *blocks, candidate, " ".join(map(str, ranks))))
    for key, count in counts.items():
        print(f"{key}={count}")
    print(f"output={output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("results.csv"))
    run(parser.parse_args().output)
