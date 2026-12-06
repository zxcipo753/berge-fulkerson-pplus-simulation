"""Check the P+ witnesses without a SAT solver, network access or third-party imports."""
from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path
import json
import hashlib


HERE = Path(__file__).resolve().parent
P = ([(i, (i + 1) % 5) for i in range(5)]
     + [(i, i + 5) for i in range(5)]
     + [(5 + i, 5 + (i + 2) % 5) for i in range(5)])
# Each number is the bit mask of a two-subset of six matching indices.
LABEL = [34, 20, 10, 36, 24, 5, 9, 33, 17, 3, 18, 6, 12, 40, 48]
STARS = {frozenset(LABEL[j] for j, e in enumerate(P) if v in e) for v in range(10)}
EXTRA = frozenset([3, 20, 40])
LINES = STARS | {EXTRA}
ALL_LINES = {frozenset([a, b, c]) for a, b, c in combinations(LABEL, 3) if a | b | c == 63}


def incidence(edges):
    inc = defaultdict(list)
    for i, ends in enumerate(edges):
        assert len(ends) in (1, 2) and len(set(ends)) == len(ends)
        for v in ends:
            inc[v].append(i)
    assert all(len(star) == 3 for star in inc.values())
    return inc


def check_coloring(edges, colors, allowed=LINES):
    assert len(edges) == len(colors) and all(c in LABEL for c in colors)
    defects = []
    for v, ids in incidence(edges).items():
        local = [colors[i] for i in ids]
        line = frozenset(local)
        assert line in allowed, (v, local)
        for j in range(6):
            assert sum(bool(c & (1 << j)) for c in local) == 1
        if line not in STARS:
            defects.append(v)
    return sorted(defects)


def check_even_cover(edges, masks):
    assert len(edges) == len(masks)
    assert all(0 < m < 32 and m.bit_count() == 2 for m in masks)
    for ids in incidence(edges).values():
        a, b, c = (masks[i] for i in ids)
        assert a ^ b ^ c == 0


def check_five_flow(edges, values):
    assert len(edges) == len(values) and all(1 <= abs(x) <= 4 for x in values)
    divergence = Counter()
    for (u, v), x in zip(edges, values):
        divergence[u] += x
        divergence[v] -= x
    assert all(x == 0 for x in divergence.values())


def edge_digest(edges):
    canonical = sorted(tuple(sorted(e)) for e in edges)
    encoded = json.dumps(canonical, separators=(',', ':')).encode('ascii')
    return hashlib.sha256(encoded).hexdigest()


def repaired_cover(edges, colors, target_masks):
    """Build a D-join with a spanning forest of the eligible edge subgraph."""
    assert all(len(e) == 2 for e in edges)
    defects = set(check_coloring(edges, colors, ALL_LINES))
    check_even_cover(P, target_masks)
    target = dict(zip(LABEL, target_masks))
    masks = [target[c] for c in colors]
    a, b, c = (target_masks[LABEL.index(d)] for d in EXTRA)
    syndrome = a ^ b ^ c
    eligible = defaultdict(list)
    for i, (u, v) in enumerate(edges):
        if (masks[i] ^ syndrome).bit_count() == 2:
            eligible[u].append((v, i))
            eligible[v].append((u, i))
    seen = set()
    for root in incidence(edges):
        if root in seen:
            continue
        parent = {root: None}
        order = [root]
        seen.add(root)
        for u in order:
            for v, i in eligible[u]:
                if v not in seen:
                    parent[v] = (u, i)
                    seen.add(v)
                    order.append(v)
        for v in reversed(order[1:]):
            if v in defects:
                u, i = parent[v]
                masks[i] ^= syndrome
                defects.symmetric_difference_update((u, v))
        if root in defects:
            return None
    check_even_cover(edges, masks)
    return masks


def partition_templates(target_masks):
    """Index ten five-layer target tables by the smaller mask of a 3+3 split."""
    tables = {}
    for permutation in permutations(range(6)):
        def move(mask):
            return sum(1 << permutation[j] for j in range(6) if mask & (1 << j))
        relabel = {d: move(d) for d in LABEL}
        if any(frozenset(relabel[d] for d in line) not in STARS for line in STARS):
            continue
        part = move(1 | 16 | 32)
        part = min(part, 63 ^ part)
        if part not in tables:
            lut = {relabel[d]: m for d, m in zip(LABEL, target_masks)}
            tables[part] = [lut[d] for d in LABEL]
    assert len(tables) == 10
    return tables


def try_five_cover(edges, colors):
    """Try Theorem 3 for any labelled BF cover in the LABEL numbering.

    Return (three-index mask, five-layer edge masks), or None when none of
    these ten particular parity tests succeeds for this choice of P stars.
    """
    target = json.loads((HERE / 'witnesses.json').read_text())['five_cover_on_P']
    for part, table in partition_templates(target).items():
        result = repaired_cover(edges, colors, table)
        if result is not None:
            return part, result
    return None


def public_blocks(base):
    base = sorted(tuple(sorted(e)) for e in base)
    first, second = base[0], base[4]
    assert (first, second) == ((0, 3), (1, 9))
    a = [e for e in base if e not in (first, second)] + [(v,) for v in first + second]
    removed = (2, 7)
    ports = [[v for e in base if w in e for v in e if v not in removed] for w in removed]
    b = [e for e in base if not set(e).intersection(removed)] + [(v,) for side in ports for v in side]
    assert [len(side) for side in ports] == [2, 2]
    return a, b


def make_ring(blocks):
    edges, colors = [], []
    connectors = []
    offset = 0
    for block, labels in blocks:
        renumber = {v: offset + k for k, v in enumerate(sorted(incidence(block)))}
        offset += len(renumber)
        for (u, v), color in zip(block[:-4], labels[:-4]):
            edges.append((renumber[u], renumber[v]))
            colors.append(color)
        connectors.append([(renumber[v], c) for (v,), c in zip(block[-4:], labels[-4:])])
    for i, current in enumerate(connectors):
        following = connectors[(i + 1) % len(connectors)]
        for (u, a), (v, b) in zip(current[2:], following[:2]):
            assert a == b
            edges.append((u, v))
            colors.append(a)
    return edges, colors


def main():
    doc = json.loads((HERE / 'witnesses.json').read_text())
    target = doc['five_cover_on_P']
    check_even_cover(P, target)
    extra_labels = [target[LABEL.index(c)] for c in EXTRA]
    syndrome = extra_labels[0] ^ extra_labels[1] ^ extra_labels[2]
    assert all((m ^ syndrome).bit_count() == 2 for m in extra_labels)
    lut = dict(zip(LABEL, target))
    assert len(ALL_LINES) == 15
    for line in ALL_LINES:
        a, b, c = line
        assert (lut[a] ^ lut[b] ^ lut[c]) == (0 if line in STARS else syndrome)
    for part, table in partition_templates(target).items():
        check_even_cover(P, table)
        assert all(((m ^ syndrome).bit_count() == 2) == ((d & part).bit_count() == 1)
                   for d, m in zip(LABEL, table))
    counts = Counter()
    for name, entry in doc['graphs'].items():
        edges, colors = entry['edges'], entry['colors']
        assert all(len(e) == 2 for e in edges)
        assert len({tuple(sorted(e)) for e in edges}) == len(edges)
        assert set(incidence(edges)) == set(range(entry['n']))
        defects = check_coloring(edges, colors)
        assert defects == entry['defects']
        if defects:
            assert len(defects) == 2 and any(set(e) == set(defects) for e in edges)
        assert repaired_cover(edges, colors, target) is not None
        counts[entry['set'], len(defects)] += 1
    assert counts == {('original', 0): 77, ('original', 2): 2, ('external', 2): 3}
    print('Graph witnesses by set and defect:', sorted(counts.items()))
    w_edges = [set(e) for e in P if 0 not in e and 1 not in e]
    for name, start in [('PCCE52-a', 0), ('PCCE52-b', 8)]:
        entry = doc['graphs'][name]
        block = set(range(start, start + 8))
        assert block.isdisjoint(entry['defects'])
        inner = [{v - start + 2 for v in e} for e in entry['edges'] if set(e) <= block]
        assert set(map(frozenset, inner)) == set(map(frozenset, w_edges))
        assert sum(len(block.intersection(e)) == 1 for e in entry['edges']) == 4
    ring = doc['ring']
    a, b = public_blocks(ring['base_edges'])
    assert len(incidence(a)) == 52 and len(incidence(b)) == 50
    aa, bb = ring['A_colors'], ring['B_colors']
    defects = check_coloring(a, aa)
    assert len(defects) == 2 and any(set(e) == set(defects) for e in a[:-4])
    assert set(aa) == set(LABEL)
    assert len(set(map(tuple, bb))) == len(bb) >= 8
    for bc in bb:
        assert not check_coloring(b, bc)
        assert aa[-2:] == bc[-4:-2] and bc[-2:] == aa[-4:-2]
    base_flow = ring['base_5_flow']
    base_edges, _ = make_ring([(a, aa), (b, bb[0])])
    check_five_flow(base_edges, base_flow)
    for k in (2, 3, 7):
        blocks = []
        for j in range(k):
            blocks.extend([(a, aa), (b, bb[j % len(bb)])])
        edges, colors = make_ring(blocks)
        assert len(incidence(edges)) == 102 * k
        assert len(check_coloring(edges, colors)) == 2 * k
        assert repaired_cover(edges, colors, target) is not None
        check_five_flow(edges, base_flow[:-4] * k + base_flow[-4:] * k)
    print('Ring tile:', 'A defects', defects, 'boundary', aa[-4:], 'B completions', len(bb))
    print('P template:', 'extra masks', sorted(extra_labels), 'syndrome', syndrome)
    for name, ref in doc['identifications'].items():
        if name == 'ring-base':
            entry = doc['graphs']['PCCE52-b']
            assert ref['sha256'] == edge_digest(ring['base_edges'])
        else:
            entry = doc['graphs'][name]
        image = ref.get('vertex_image', list(range(entry['n'])))
        assert sorted(image) == list(range(entry['n']))
        assert edge_digest([(image[u], image[v]) for u, v in entry['edges']]) == ref['sha256']
    print('Public graph identifications checked:', len(doc['identifications']))


if __name__ == '__main__':
    main()
