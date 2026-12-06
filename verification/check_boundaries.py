"""Independently decide the two pure Petersen boundary spectra. Standard library only.

Each variable is an edge or a dangling end. Domains are masks over the 15
edges of P. Pure Petersen coloring is adjacency preservation because P is
triangle-free. Search only the two fixed reference multipoles, with one
ordered connector fixed up to Aut(P).
"""
from collections import deque
from itertools import combinations
import json
from verify import HERE, P, incidence, make_ring, public_blocks


NEIGHBOR = [sum(1 << j for j, e in enumerate(P) if i != j and set(e).intersection(f))
            for i, f in enumerate(P)]
FULL = (1 << len(P)) - 1
SUPPORT = [0] * (FULL + 1)
for mask in range(1, FULL + 1):
    bit = mask & -mask
    SUPPORT[mask] = NEIGHBOR[bit.bit_length() - 1] | SUPPORT[mask ^ bit]


def distance_reps():
    frontier = {0}
    seen = set()
    reps = []
    while frontier:
        reps.append(min(frontier))
        seen.update(frontier)
        frontier = {k for j in frontier for k in range(15) if NEIGHBOR[j] >> k & 1} - seen
    assert len(reps) == 4
    return reps


def feasible(block, b):
    neighbors = [set() for e in block]
    for ids in incidence(block).values():
        for i, j in combinations(ids, 2):
            neighbors[i].add(j)
            neighbors[j].add(i)
    domains = [FULL] * len(block)
    left = len(block) - 4
    domains[left], domains[left + 1] = 1, 1 << b
    visits = 0

    def solve(dom, changed):
        nonlocal visits
        visits += 1
        pending = deque(changed)
        while pending:
            i = pending.popleft()
            supported = SUPPORT[dom[i]]
            for j in neighbors[i]:
                new = dom[j] & supported
                if not new:
                    return False
                if new != dom[j]:
                    dom[j] = new
                    pending.append(j)
        i = min((i for i, d in enumerate(dom) if d & (d - 1)),
                key=lambda j: (dom[j].bit_count(), -len(neighbors[j])), default=None)
        if i is None:
            return True
        remaining = dom[i]
        while remaining:
            bit = remaining & -remaining
            child = dom.copy()
            child[i] = bit
            if solve(child, [i]):
                return True
            remaining ^= bit
        return False

    return solve(domains, [left, left + 1]), visits


def check_ring_topology(edges):
    """Use fundamental-cycle signatures to list all cuts of at most three edges."""
    inc = incidence(edges)
    adjacency = {v: [(edges[i][0] + edges[i][1] - v, i) for i in ids] for v, ids in inc.items()}
    root = next(iter(inc))
    parent_edge = {}
    depth = {root: 0}
    order = [root]
    for u in order:
        for v, i in adjacency[u]:
            if v not in depth:
                depth[v] = depth[u] + 1
                parent_edge[v] = (u, i)
                order.append(v)
    assert len(order) == len(inc)
    tree_edges = {i for _, i in parent_edge.values()}
    column = [0] * len(edges)
    for j, chord in enumerate(i for i in range(len(edges)) if i not in tree_edges):
        u, v = edges[chord]
        bit = 1 << j
        column[chord] = bit
        while u != v:
            if depth[u] < depth[v]:
                u, v = v, u
            u, i = parent_edge[u]
            column[i] |= bit
    # A cut has XOR zero in every fundamental-cycle coordinate.
    inverse = {s: i for i, s in enumerate(column)}
    assert 0 not in inverse and len(inverse) == len(edges)
    triples = set()
    for i, j in combinations(range(len(edges)), 2):
        k = inverse.get(column[i] ^ column[j], -1)
        if k > j:
            triples.add(frozenset((i, j, k)))
    assert triples == {frozenset(ids) for ids in inc.values()}
    girth = len(edges)
    for start in inc:
        dist, parent = {start: 0}, {start: None}
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for v, _ in adjacency[u]:
                if v not in dist:
                    dist[v] = dist[u] + 1
                    parent[v] = u
                    queue.append(v)
                elif parent[u] != v and parent[v] != u:
                    girth = min(girth, dist[u] + dist[v] + 1)
    assert girth == 5
    print('R2 topology:', len(inc), 'vertices, girth', girth, 'and only vertex-star 3-cuts')


def main():
    tile = json.loads((HERE / 'witnesses.json').read_text())['ring']
    a, b = public_blocks(tile['base_edges'])
    edges, _ = make_ring([(a, tile['A_colors']), (b, tile['B_colors'][0])] * 2)
    check_ring_topology(edges)
    for name, block, wanted in zip('AB', [a, b], [{1}, {0}]):
        found = set()
        for d, representative in enumerate(distance_reps()):
            ok, visits = feasible(block, representative)
            if ok:
                found.add(d)
            print(name, d, ok, visits, flush=True)
        assert found == wanted


if __name__ == '__main__':
    main()
