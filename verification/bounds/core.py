"""Local parity tests and graph utilities. No external packages are required."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from verify import ALL_LINES, EXTRA, LABEL, LINES, STARS, check_coloring, check_even_cover, incidence, make_ring, public_blocks

PARTS = tuple(p for p in range(32) if p.bit_count() == 3)
SPREAD = ALL_LINES - STARS
LINES_SORTED = sorted(ALL_LINES, key=lambda line: sorted(line))


def dataset():
    data = json.loads((HERE.parent / 'witnesses.json').read_text())
    graphs = dict(data['graphs'])
    tile = data['ring']
    a, b = public_blocks(tile['base_edges'])
    for k in (1, 2, 3, 7):
        blocks = []
        for i in range(k):
            blocks.extend([(a, tile['A_colors']), (b, tile['B_colors'][i % len(tile['B_colors'])])])
        edges, colors = make_ring(blocks)
        graphs[f'R{k}'] = dict(n=102*k, edges=edges, colors=colors)
    return graphs


def components(n, edges, colors, part):
    parent = list(range(n))
    def root(u):
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        return u
    for (u, v), d in zip(edges, colors):
        if (part & d).bit_count() == 1:
            x, y = root(u), root(v)
            if x != y:
                parent[x] = y
    return [root(u) for u in range(n)]


def vertex_stars(inc, colors):
    return [frozenset(colors[e] for e in inc[v]) for v in range(len(inc))]


def good_parts(edges, colors, defects):
    if not defects:
        return list(PARTS)
    n = 2 * len(edges) // 3
    out = []
    for p in PARTS:
        groups = components(n, edges, colors, p)
        odd = set()
        for v in defects:
            odd.symmetric_difference_update((groups[v],))
        if not odd:
            out.append(p)
    return out


def odd_shores(edges, colors, defects):
    n = 2 * len(edges) // 3
    result = {}
    for p in PARTS:
        ids = components(n, edges, colors, p)
        counts = Counter(ids[v] for v in defects)
        odd = [k for k in counts if counts[k] % 2]
        if not odd:
            continue
        size = Counter(ids)
        r = min(odd, key=lambda k: (size[k], k))
        shore = [v for v in range(n) if ids[v] == r]
        boundary = [i for i, (u, v) in enumerate(edges) if (ids[u] == r) != (ids[v] == r)]
        bcount = Counter(colors[i] for i in boundary)
        assert all(bcount[c] % 2 == 1 for c in LABEL if (c & p).bit_count() != 1)
        assert not len(shore) % 2 and len(boundary) >= 6
        result[str(p)] = dict(vertices=shore, boundary=boundary)
    return result


def kempe(edges, inc, colors, rng, restricted=False):
    i, j = rng.sample(range(6), 2)
    bits = (1 << i) | (1 << j)
    chosen = rng.randrange(len(edges))
    if (colors[chosen] & bits).bit_count() != 1:
        return False
    first = edges[chosen][0]
    v, e = first, chosen
    cycle = []
    while True:
        cycle.append(e)
        a, b = edges[e]
        v = a + b - v
        if v == first:
            break
        e = next(j for j in inc[v] if j != e and (colors[j] & bits).bit_count() == 1)
    for e in cycle:
        colors[e] ^= bits
    if restricted:
        touched = {v for e in cycle for v in edges[e]}
        if any(frozenset(colors[e] for e in inc[v]) not in LINES for v in touched):
            for e in cycle:
                colors[e] ^= bits
            return False
    return True


def save(path, data):
    temp = path.with_suffix('.new')
    temp.write_text(json.dumps(data, separators=(',', ':')) + '\n')
    temp.replace(path)
