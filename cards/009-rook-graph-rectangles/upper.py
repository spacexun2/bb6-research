"""Write explicit recursive tree-decompositions, without any search."""
import json
from itertools import product
from pathlib import Path


def clique(cells):
    return len({i for i, j in cells}) <= 1 or len({j for i, j in cells}) <= 1


def pack(bags, edges, refine):
    """Contract empty bags, then explicitly refine every non-clique bag."""
    graph = {x: set() for x in bags}
    for x, y in edges:
        graph[x].add(y)
        graph[y].add(x)
    for x in list(graph):
        if bags[x]:
            continue
        neighbours = sorted(graph.pop(x))
        for y in neighbours:
            graph[y].remove(x)
        for y in neighbours[1:]:
            graph[neighbours[0]].add(y)
            graph[y].add(neighbours[0])
    index = {x: i for i, x in enumerate(graph)}
    return {
        "edges": [[index[x], index[y]] for x in graph for y in sorted(graph[x]) if x < y],
        "bags": [{"cells": sorted(bags[x]),
                  "refine": None if clique(bags[x]) else refine(x, bags[x])}
                 for x in graph]
    }


def forest_cover(_, cells):
    """For a bipartite forest, use its vertices as the nodes and incident stars as bags."""
    bags = {}
    edges = []
    for i, j in sorted(cells):
        row, col = f"r{i}", f"c{j}"
        bags.setdefault(row, set()).add((i, j))
        bags.setdefault(col, set()).add((i, j))
        edges.append((row, col))
    graph = {v: [] for v in bags}
    for x, y in edges:
        graph[x].append(y)
        graph[y].append(x)
    unseen = set(bags)
    roots = []
    while unseen:
        roots.append(min(unseen))
        stack = [roots[-1]]
        while stack:
            x = stack.pop()
            if x in unseen:
                unseen.remove(x)
                stack.extend(graph[x])
    if len(edges) != len(bags) - len(roots):
        raise ValueError("a forest bag contains a cycle")
    edges.extend(zip(roots, roots[1:]))
    return pack(bags, edges, None)


# Row leaves 1,...,5 and column leaves a,...,e. Each triple is an internal
# node and its two children. Join the last internal node to the remaining leaf.
CENTER = [("A", "e", "4"), ("B", "A", "b"), ("C", "d", "5"), ("D", "C", "2"),
          ("E", "D", "c"), ("F", "B", "E"), ("G", "F", "a"), ("H", "G", "3")]
LEAF = [("A", "e", "2"), ("B", "A", "d"), ("C", "B", "c"), ("D", "C", "b"),
        ("E", "D", "5"), ("F", "E", "4"), ("G", "F", "3"), ("H", "G", "a")]


def route(cells, names, triples):
    """A cell is present on the entire path between its row and column leaves."""
    edges = [(x, y) for x, a, b in triples for y in (a, b)] + [("H", "1")]
    graph = {v: [] for v in "12345abcdeABCDEFGH"}
    for x, y in edges:
        graph[x].append(y)
        graph[y].append(x)
    bags = {v: set() for v in graph}
    for i, j in cells:
        start, end = str(names[i]), "abcde"[names[j] - 1]
        parent = {start: None}
        stack = [start]
        while stack:
            x = stack.pop()
            for y in graph[x]:
                if y not in parent:
                    parent[y] = x
                    stack.append(y)
        x = end
        while x is not None:
            bags[x].add((i, j))
            x = parent[x]
    # Restriction to a smaller board may leave an entire forest in a single bag.
    if cells in bags.values():
        return forest_cover(None, cells)
    return pack(bags, edges, forest_cover)


def star(n):
    labels = {3: [1, 3, 5], 4: [1, 2, 3, 5], 5: [1, 2, 3, 4, 5]}[n]
    names = dict(enumerate(labels, 1))
    group = {i: (v + 1) // 2 for i, v in names.items()}
    bags = {node: set() for node in range(4)}
    for i, j in product(names, repeat=2):
        bags[group[i]].add((i, j))
        bags[group[j]].add((i, j))
        if group[i] != group[j]:
            bags[0].add((i, j))

    def refine(node, cells):
        if node == 0:
            return route(cells, names, CENTER)
        order = sorted(names, key=lambda i: (group[i] != node, i))
        return route(cells, {i: k for k, i in enumerate(order, 1)}, LEAF)

    return pack(bags, [(0, leaf) for leaf in (1, 2, 3)], refine)


def split(rows, cols):
    """Paths indexed by columns, retaining the pivot in both row parts."""
    cut = len(rows) // 2
    return {j: {(i, t) for i, t in product(rows, cols)
                if (t >= j if i in rows[:cut] else t <= j)} for j in cols}


def glue(pivot, cells, splits_left=2):
    """Split the two rectangles meeting at pivot. Connect paths by a column clique."""
    bags = {0: {(i, j) for i, j in cells if j == pivot}}
    edges = []
    for side in (1, -1):
        part = {(i, j) for i, j in cells if side * (j - pivot) > 0}
        if not part:
            continue
        rows = sorted({i for i, j in part})
        cols = sorted({pivot} | {j for i, j in part})
        if len(rows) == 1:
            node = side * pivot
            bags[node] = set(product(rows, cols))
            edges.append((0, node))
        else:
            path = split(rows, cols)
            bags.update({side * j: bag for j, bag in path.items()})
            edges.extend((side * j, side * k) for j, k in zip(cols, cols[1:]))
            edges.append((0, side * pivot))
    def refine(node, bag):
        if splits_left == 1:
            return forest_cover(node, bag)
        return glue(abs(node), bag, splits_left - 1)

    return pack(bags, edges, refine)


def build(n):
    if n == 1:
        return None
    if n in (3, 4, 5):
        return star(n)
    indices = list(range(1, n + 1))
    return pack(split(indices, indices), zip(indices, indices[1:]),
                forest_cover if n == 2 else glue)


if __name__ == "__main__":
    dest = Path(__file__).with_name("upper.json")
    data = {str(n): build(n) for n in range(1, 7)}
    dest.write_bytes((json.dumps(data, separators=(",", ":")) + "\n").encode("utf-8"))
