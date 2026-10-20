#!/usr/bin/env python3
"""
Minimal, dependency-free Newick tools for the phylogeny <-> space <-> histology
hypothesis test.

Only the tree TOPOLOGY is used (branch lengths are parsed but ignored), because
the chosen phylogenetic-distance metric is the unweighted node/edge count on the
path between two tips:

    topological_distance(a, b) = number of edges on the path a--b
                               = depth(a) + depth(b) - 2 * depth(LCA(a, b))

This is computed exactly via an undirected breadth-first search from each tip.
"""
import re
from collections import deque


class Node:
    __slots__ = ("name", "children", "parent", "_id", "blen")

    def __init__(self):
        self.name = None
        self.children = []
        self.parent = None
        self.blen = 0.0          # branch length above this node (SNVs); 0 if unspecified


def parse_newick(text):
    """Parse a Newick string into a tree; return the root Node."""
    s = text.strip()
    s = s[s.index("("):] if "(" in s else s
    s = s.rstrip().rstrip(";")
    pos = 0

    def parse_clade():
        nonlocal pos
        node = Node()
        if s[pos] == "(":
            pos += 1
            while True:
                child = parse_clade()
                child.parent = node
                node.children.append(child)
                if s[pos] == ",":
                    pos += 1
                    continue
                if s[pos] == ")":
                    pos += 1
                    break
        m = re.match(r"[^,:()]+", s[pos:])      # node label (tip name or support)
        if m:
            node.name = m.group(0)
            pos += len(m.group(0))
        if pos < len(s) and s[pos] == ":":       # branch length (kept, for patristic distance)
            pos += 1
            m = re.match(r"[-0-9.eE+]+", s[pos:])
            if m:
                try:
                    node.blen = float(m.group(0))
                except ValueError:
                    node.blen = 0.0
                pos += len(m.group(0))
        return node

    return parse_clade()


def _index(root):
    """Assign each node an integer id; return (nodes, adjacency, tip_ids_by_name)."""
    nodes, adj, tips = [], [], {}
    stack = [root]
    while stack:
        n = stack.append if False else stack.pop()
        n._id = len(nodes)        # type: ignore[attr-defined]
        nodes.append(n)
        for c in n.children:
            stack.append(c)
    adj = [[] for _ in nodes]
    for n in nodes:
        for c in n.children:
            adj[n._id].append(c._id)   # type: ignore[attr-defined]
            adj[c._id].append(n._id)   # type: ignore[attr-defined]
        if not n.children and n.name:
            tips[n.name] = n._id       # type: ignore[attr-defined]
    return nodes, adj, tips


def topological_distances(root, drop=("Ancestral",)):
    """
    Return (tip_names, D) where D[i, j] is the number of edges between tip i and
    tip j. `drop` removes technical tips (e.g. the rooted 'Ancestral'/germline).
    """
    import numpy as np
    nodes, adj, tips = _index(root)
    names = [t for t in tips if t not in drop]
    idx = [tips[t] for t in names]
    n = len(names)
    D = np.zeros((n, n), dtype=int)
    id_to_row = {tips[t]: r for r, t in enumerate(names)}
    for r, start in enumerate(idx):                 # BFS from each kept tip
        dist = [-1] * len(nodes)
        dist[start] = 0
        q = deque([start])
        while q:
            u = q.popleft()
            for v in adj[u]:
                if dist[v] < 0:
                    dist[v] = dist[u] + 1
                    q.append(v)
        for other_id, c in id_to_row.items():
            D[r, c] = dist[other_id]
    return names, D


def patristic_distances(root, drop=("Ancestral",)):
    """
    Return (tip_names, D) where D[i, j] is the patristic distance = the sum of
    branch lengths (mutations) on the path between tip i and tip j. This is the
    mutation-scaled counterpart of topological_distances (which counts edges),
    and does not depend on sampling density the way edge counts do.
    """
    import numpy as np
    nodes, adj, tips = _index(root)
    # weighted adjacency: edge weight = branch length of the child node
    wadj = [[] for _ in nodes]
    for n in nodes:
        for c in n.children:
            w = float(getattr(c, "blen", 0.0) or 0.0)
            wadj[n._id].append((c._id, w))     # type: ignore[attr-defined]
            wadj[c._id].append((n._id, w))     # type: ignore[attr-defined]
    names = [t for t in tips if t not in drop]
    idx = [tips[t] for t in names]
    n = len(names)
    D = np.zeros((n, n), dtype=float)
    id_to_row = {tips[t]: r for r, t in enumerate(names)}
    for r, start in enumerate(idx):                 # weighted BFS from each kept tip (tree -> unique paths)
        dist = [-1.0] * len(nodes)
        dist[start] = 0.0
        q = deque([start])
        while q:
            u = q.popleft()
            for v, w in wadj[u]:
                if dist[v] < 0:
                    dist[v] = dist[u] + w
                    q.append(v)
        for other_id, c in id_to_row.items():
            D[r, c] = dist[other_id]
    return names, D


if __name__ == "__main__":
    import sys
    names, D = topological_distances(parse_newick(open(sys.argv[1]).read()))
    print(f"{len(names)} tips; D symmetric={bool((D == D.T).all())}; diag0={bool((D.diagonal()==0).all())}")
    print("max topo dist:", int(D.max()), "min off-diag:", int(D[D > 0].min()))
