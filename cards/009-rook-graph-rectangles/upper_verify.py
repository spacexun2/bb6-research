"""Verify a recursive rook certificate directly from the definition; no generator imports."""
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def connected(nodes, neighbours):
    if not nodes:
        return False
    seen = set()
    stack = [min(nodes)]
    while stack:
        x = stack.pop()
        if x not in seen:
            seen.add(x)
            stack.extend((neighbours[x] & nodes) - seen)
    return seen == nodes


def adjacent(x, y):
    return x[0] == y[0] or x[1] == y[1]


def check(vertices, certificate, name, depth, stats, verbose):
    pairs = list(combinations(sorted(vertices), 2))
    if certificate is None:
        require(all(adjacent(u, v) for u, v in pairs), name + " non-clique leaf")
        stats["clique"] += 1
        if verbose:
            print(name, "clique", len(vertices))
        return depth

    require(depth < 4, name + " depth limit")
    require(set(certificate) == {"edges", "bags"}, name + " unexpected fields")
    bags = certificate["bags"]
    nodes = set(range(len(bags)))
    neighbours = {x: set() for x in nodes}
    for x, y in certificate["edges"]:
        require(type(x) is int and type(y) is int and x in nodes and y in nodes
                and x != y and y not in neighbours[x], name + " invalid tree edge")
        neighbours[x].add(y)
        neighbours[y].add(x)
    require(len(certificate["edges"]) == len(bags) - 1 and connected(nodes, neighbours),
            name + " not a tree")

    carriers = {v: set() for v in vertices}
    children = []
    for i, bag in enumerate(bags):
        require(set(bag) == {"cells", "refine"}, name + " bad bag fields")
        require(all(len(v) == 2 and all(type(c) is int for c in v) for v in bag["cells"]),
                name + " non-integral cell")
        cells = set(map(tuple, bag["cells"]))
        require(cells and cells < vertices and len(cells) == len(bag["cells"]),
                name + " empty, improper or duplicated bag contents")
        for v in cells:
            carriers[v].add(i)
        children.append(cells)
    for v, nodes_v in carriers.items():
        require(connected(nodes_v, neighbours), f"{name} missing or disconnected cell {v}")
        stats["carrier"] += 1
    for v, w in pairs:
        if adjacent(v, w):
            require(carriers[v] & carriers[w], f"{name} missing edge {v} {w}")
            stats["edge"] += 1

    stats["tree"] += 1
    stats[depth + 1] += len(bags)
    if verbose:
        print(name, "tree", len(bags), "bags checked")
    return max(check(child, bags[i]["refine"], f"{name}/{i}", depth + 1, stats, verbose)
               for i, child in enumerate(children))


def verify(data, verbose):
    require(set(data) == set("123456"), "need one certificate for each n=1,...,6")
    print("n depth bags-by-depth trees terminal-cliques carrier-tests edge-tests")
    for n, bound in enumerate((0, 2, 3, 3, 3, 4), 1):
        vertices = set(product(range(1, n + 1), repeat=2))
        stats = Counter()
        depth = check(vertices, data[str(n)], str(n), 0, stats, verbose)
        require(depth <= bound, f"n={n} depth exceeds {bound}")
        print(n, depth, "/".join(str(stats[d]) for d in range(1, depth + 1)) or "-",
              stats["tree"], stats["clique"], stats["carrier"], stats["edge"])
    print("PASS: upper bounds only")


if __name__ == "__main__":
    raw = Path(__file__).with_name("upper.json").read_bytes()
    print("upper.json SHA-256", sha256(raw).hexdigest())
    verify(json.loads(raw), "--verbose" in sys.argv)
