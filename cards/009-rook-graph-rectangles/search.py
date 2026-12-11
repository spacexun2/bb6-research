"""Bounded single-process search for small rook-graph tree decompositions."""

from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import comb
from os import name
from random import Random
from time import perf_counter


def pin_one_cpu():
    if name == "nt":
        import ctypes
        from ctypes import wintypes

        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel.GetCurrentProcess.restype = wintypes.HANDLE
        kernel.GetProcessAffinityMask.argtypes = [wintypes.HANDLE] + [ctypes.POINTER(ctypes.c_size_t)] * 2
        kernel.SetProcessAffinityMask.argtypes = [wintypes.HANDLE, ctypes.c_size_t]
        process = kernel.GetCurrentProcess()
        allowed, system = ctypes.c_size_t(), ctypes.c_size_t()
        if not kernel.GetProcessAffinityMask(process, ctypes.byref(allowed), ctypes.byref(system)):
            raise ctypes.WinError(ctypes.get_last_error())
        cpu = allowed.value & -allowed.value
        if not kernel.SetProcessAffinityMask(process, cpu):
            raise ctypes.WinError(ctypes.get_last_error())
        if not kernel.GetProcessAffinityMask(process, ctypes.byref(allowed), ctypes.byref(system)):
            raise ctypes.WinError(ctypes.get_last_error())
        if allowed.value != cpu:
            raise RuntimeError("CPU affinity readback differs")
        return cpu.bit_length() - 1
    from os import sched_getaffinity, sched_setaffinity

    cpu = min(sched_getaffinity(0))
    sched_setaffinity(0, {cpu})
    assert sched_getaffinity(0) == {cpu}
    return cpu


def reached(adj, start, allowed):
    seen = {start}
    pending = [start]
    while pending:
        for nxt in adj[pending.pop()] & allowed - seen:
            pending.append(nxt)
            seen.add(nxt)
    return seen


def graph(edges, size):
    adj = [set() for _ in range(size)]
    for u, v in edges:
        if u == v or not (0 <= u < size and 0 <= v < size) or v in adj[u]:
            raise ValueError("tree")
        adj[u].add(v)
        adj[v].add(u)
    if size == 0 or len(edges) != size - 1 or len(reached(adj, 0, set(range(size)))) != size:
        raise ValueError("tree")
    return adj


def check(edges, bags, n):
    """Check the literal bags by vertex coverage, running intersection and edges."""
    adj = graph(edges, len(bags))
    occurrences = [[set() for _ in range(n)] for _ in range(n)]
    for v, bag in enumerate(bags):
        for i, j in bag:
            if not (0 <= i < n and 0 <= j < n):
                raise ValueError("vertex outside grid")
            occurrences[i][j].add(v)
    for i in range(n):
        for j in range(n):
            where = occurrences[i][j]
            if not where:
                raise ValueError("vertex coverage")
            if reached(adj, min(where), where) != where:
                raise ValueError("running intersection")
            if any(not where & occurrences[i][k] for k in range(j)):
                raise ValueError("row edge coverage")
            if any(not where & occurrences[k][j] for k in range(i)):
                raise ValueError("column edge coverage")


def exact_bag(bag, n):
    """Independent check from bag cells, grouped by identical row neighborhoods."""
    neighbors = [0] * n
    for i, j in bag:
        neighbors[i] |= 1 << j
    kinds = list(Counter(neighbors).items())
    best = 0
    for mask in range(1, 1 << len(kinds)):
        common, count = (1 << n) - 1, 0
        for k, (columns, multiplicity) in enumerate(kinds):
            if mask & (1 << k):
                common &= columns
                count += multiplicity
        best = max(best, min(count, common.bit_count()))
    return best


def literal_bags(adj, rows, cols):
    """Construct cells independently by testing whether a node lies on a path."""
    dist = []
    for start in range(len(adj)):
        levels = {start: 0}
        queue = [start]
        for v in queue:
            for neighbor in sorted(adj[v] - levels.keys()):
                levels[neighbor] = levels[v] + 1
                queue.append(neighbor)
        dist.append(levels)
    return [{(i, j) for i, a in enumerate(rows) for j, b in enumerate(cols)
             if dist[a][v] + dist[v][b] == dist[a][b]} for v in range(len(adj))]


def weights(n, slots):
    for cuts in combinations(range(n + slots - 1), slots - 1):
        yield tuple(right - left - 1 for left, right in zip((-1,) + cuts, cuts + (n + slots - 1,)))


def endpoints(slots, profile):
    return [v for v, count in zip(slots, profile) for _ in range(count)]


class Model:
    def __init__(self, label, edges, leaves_only):
        self.label, self.edges = label, edges
        self.adj = graph(edges, len(edges) + 1)
        nodes = set(range(len(self.adj)))
        self.slots = sorted(v for v in nodes if not leaves_only or len(self.adj[v]) == 1)
        self.full = (1 << len(self.slots)) - 1
        self.pairs = []
        for v, neighbors in enumerate(self.adj):
            branches = [reached(self.adj, x, nodes - {v}) for x in sorted(neighbors)]
            masks = [sum(1 << i for i, w in enumerate(self.slots) if w in branch) for branch in branches]
            unions = {0}
            for mask in masks:
                unions |= {u | mask for u in unions}
            outside = 0
            for mask in masks:
                outside |= mask
            self.pairs.append([(self.full ^ (outside ^ u), self.full ^ u) for u in sorted(unions)])
        template = literal_bags(self.adj, self.slots, self.slots)
        check(self.edges, template, len(self.slots))
        for v, pairs in enumerate(self.pairs):
            reconstructed = {(i, j) for i in range(len(self.slots)) for j in range(len(self.slots))
                             if any((a >> i) & (b >> j) & 1 for a, b in pairs)}
            assert reconstructed == template[v]
        self.masks = sorted({m for pairs in self.pairs for pair in pairs for m in pair})
        index = {m: i for i, m in enumerate(self.masks)}
        self.pairs = [[(index[a], index[b]) for a, b in pairs] for pairs in self.pairs]

    def sums(self, profile):
        return tuple(sum(val for i, val in enumerate(profile) if mask & (1 << i)) for mask in self.masks)

    def score(self, row_sums, col_sums):
        scores = []
        for choices in self.pairs:
            best = 0
            for a, b in choices:
                rows, cols = row_sums[a], col_sums[b]
                side = rows if rows < cols else cols
                if side > best:
                    best = side
            scores.append(best)
        return tuple(scores)

    def verify(self, n, r, c, expected):
        bags = literal_bags(self.adj, endpoints(self.slots, r), endpoints(self.slots, c))
        check(self.edges, bags, n)
        actual = tuple(exact_bag(bag, n) for bag in bags)
        assert actual == expected, (self.label, n, r, c, expected, actual)


def controls():
    edges = [(0, 1), (0, 2), (0, 3)]
    star = Model("figure4", edges, True)
    for n in range(3, 21):
        k = (n + 2) // 3
        sizes = tuple(n // 3 + (i < n % 3) for i in range(3))
        labels = endpoints(star.slots, sizes)
        cells = {(i, j) for i in range(n) for j in range(n)}
        figure = [{(i, j) for i, j in cells if labels[i] != labels[j]}]
        figure.extend({(i, j) for i, j in cells if group in (labels[i], labels[j])} for group in star.slots)
        check(edges, figure, n)
        assert figure == literal_bags(star.adj, labels, labels)
        scores = tuple(exact_bag(bag, n) for bag in figure)
        assert scores == star.score(star.sums(sizes), star.sums(sizes))
        assert max(scores) == k
        print(f"figure4 n={n} groups={sizes} bags={scores} target={k} strict_hit=no")
    all_cells = {(i, j) for i in range(2) for j in range(2)}
    broken = [([], [all_cells - {(0, 0)}], "vertex coverage"),
              ([(0, 1)], [{(0, 0), (0, 1)}, {(1, 0), (1, 1)}], "column edge coverage"),
              ([(0, 1)], [{(0, 0), (1, 0)}, {(0, 1), (1, 1)}], "row edge coverage"),
              ([(0, 1), (1, 2)], [all_cells, all_cells - {(0, 0)}, {(0, 0)}], "running intersection"),
              ([(0, 1), (1, 2), (2, 0)], [all_cells] * 3, "tree")]
    for edges, bags, reason in broken:
        try:
            check(edges, bags, 2)
        except ValueError as error:
            assert str(error) == reason, (reason, str(error))
            print(f"negative rejected={reason}")
        else:
            raise AssertionError(f"accepted negative control: {reason}")
    complete = [{(i, j) for i in range(4) for j in range(4)}]
    check([], complete, 4)
    assert exact_bag(complete[0], 4) == 4 > 2
    print("negative valid decomposition, full 4x4 bag fails strict target 2")


def run(model, n, samples, rng):
    if samples is None:
        profiles = [(w, model.sums(w)) for w in weights(n, len(model.slots))]
        cases = combinations_with_replacement(profiles, 2)
        expected_count = comb(len(profiles) + 1, 2)
    else:
        cuts_space = range(n + len(model.slots) - 1)

        def sample():
            cuts = tuple(sorted(rng.sample(cuts_space, len(model.slots) - 1)))
            w = tuple(b - a - 1 for a, b in zip((-1,) + cuts, cuts + (len(cuts_space),)))
            return w, model.sums(w)

        cases = ((sample(), sample()) for _ in range(samples))
        expected_count = samples
    distinct = set()
    best, hits, active, checked = n + 1, 0, 0, 0
    target = (n + 2) // 3
    for k, ((r, rs), (c, cs)) in enumerate(cases):
        if samples is not None:
            distinct.add(tuple(sorted((r, c))))
        active += all(a or b for a, b in zip(r, c))
        scores = model.score(rs, cs)
        value = max(scores)
        if value < best:
            best, best_case = value, (r, c, scores)
        if value < target:
            hits += 1
            model.verify(n, r, c, scores)
            print(f"HIT {model.label} n={n} target={target} rows={r} cols={c} bags={scores}", flush=True)
        elif k in (0, expected_count // 2, expected_count - 1):
            model.verify(n, r, c, scores)
            checked += 1
    assert k + 1 == expected_count
    model.verify(n, *best_case)
    checked += 1
    unique = len(distinct) if samples is not None else expected_count
    print(f"{model.label} n={n:2} cases={expected_count:6} unique={unique:6} all_sites_used={active:6} "
          f"best={best} target={target} hits={hits} literal_checks={checked + hits} best_case={best_case}", flush=True)
    return expected_count, hits, checked + hits


def path(size):
    return [(v, v + 1) for v in range(size - 1)]


def star(leaves):
    return [(0, v) for v in range(1, leaves + 1)]


def binary_caterpillar(leaves):
    internal = leaves - 2
    attach = [0, *range(internal), internal - 1]
    return path(internal) + [(v, internal + i) for i, v in enumerate(attach)]


def main():
    start = perf_counter()
    print(f"logical_cpu={pin_one_cpu()} rng_seed=20261211", flush=True)
    controls()
    fork5 = [(0, 1), (0, 2), (0, 3), (3, 4)]
    fork6 = [(0, 1), (0, 2), (0, 3), (3, 4), (3, 5)]
    three_cherries = [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5), (2, 6), (2, 7), (3, 8), (3, 9)]
    all_sites = [Model(label, edges, False) for label, edges in
                 [("path4-all", path(4)), ("path5-all", path(5)), ("fork5-all", fork5),
                  ("double-fork6-all", fork6), ("star4-all", star(4))]]
    small_leaf = ([Model(f"star{k}-leaf", star(k), True) for k in (3, 4, 5)]
                  + [Model(f"binary{k}-leaf", binary_caterpillar(k), True) for k in (4, 5, 6)]
                  + [Model("cherries6-leaf", three_cherries, True)])
    extra_leaf = ([Model(f"star{k}-leaf", star(k), True) for k in (6, 7, 8)]
                  + [Model(f"binary{k}-leaf", binary_caterpillar(k), True) for k in (7, 8)])
    rng = Random(20261211)
    totals = [0, 0, 0]
    for category, schedule in [
        ("exhaustive", [(m, n, None) for m in all_sites + small_leaf
                        for n in ((4, 5, 6, 7) if len(m.slots) == 6 else (4, 5, 6, 7, 8))]),
        ("sampled", [(m, n, 320) for m in all_sites + small_leaf + extra_leaf
                     for n in (7, 8, 10, 11, 12, 13, 16, 20, 24, 30)]),
    ]:
        print(f"[{category}]", flush=True)
        subtotal = [0, 0, 0]
        for model, n, samples in schedule:
            for i, count in enumerate(run(model, n, samples, rng)):
                subtotal[i] += count
        print(f"{category} groups={len(schedule)} cases={subtotal[0]} hits={subtotal[1]} literal_checks={subtotal[2]}")
        totals = [x + y for x, y in zip(totals, subtotal)]
    print(f"total cases={totals[0]} hits={totals[1]} literal_checks={totals[2]} elapsed_s={perf_counter() - start:.2f}")


if __name__ == "__main__":
    main()
