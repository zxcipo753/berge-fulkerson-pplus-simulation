"""Decide targeted 4/5-pole joins using actual P+ boundary words and extensions."""

from itertools import permutations, product

from functools import lru_cache

from random import Random

from core import *

from verify import P

def side(edges, subset, ordered=None):
    vertices=set(subset)
    cut=[u if u in vertices else v for u,v in edges if (u in vertices)!=(v in vertices)]
    ends=cut if ordered is None else ordered
    relabel={v:i for i,v in enumerate(sorted(vertices))}
    return [(relabel[u],relabel[v]) for u,v in edges if u in vertices and v in vertices]+[(relabel[u],) for u in ends]

def poles():
    graphs=dataset()
    ring=json.loads((HERE.parent/'witnesses.json').read_text())['ring']
    a,b=public_blocks(ring['base_edges'])
    w=side(P,range(2,10))
    collection={'A52':a,'B50':b,'W8':w,'C5':side(P,range(5))}
    for g in ['PCCE52-a','PCCE52-b']:
        es=graphs[g]['edges']
        collection['F17']=side(es,range(17))
        collection['Q35'+g[-1]]=side(es,range(17,52))
    for g,tag in [('hog-57280-68','68'),('putman-112-main','112m'),('putman-112-d3','112d')]:
        es=graphs[g]['edges'];near=[v+u for u,v in es if 0 in (u,v)]
        collection['P3-'+tag]=side(es,set(range(graphs[g]['n']))-{0,*near[:2]})
    return collection

@lru_cache(maxsize=1)
def group():
    moves=[]
    for pi in permutations(range(6)):
        f={d:sum(1<<pi[i] for i in range(6) if d>>i&1) for d in LABEL}
        if {frozenset(f[d] for d in s) for s in LINES}==LINES and frozenset(f[d] for d in EXTRA)==EXTRA:
            moves.append(f)
    assert len(moves)==24
    return moves

def orbit(word):
    return {tuple(f[d] for d in word) for f in group()}

def reps(k):
    seen=set(); ans=[]; labels=set(LABEL)
    for prefix in product(sorted(labels),repeat=k-1):
        d=63 if k%2 else 0
        for x in prefix:d^=x
        w=prefix+(d,)
        if d in labels and w not in seen:
            ans.append(w);seen.update(orbit(w))
    Random(20261206).shuffle(ans)
    # Tait boundary patterns are quick. Include every orbit if needed later.
    def priority(w):
        s=set(w)
        return 0 if any(s<=line for line in STARS) else 1 if len(s)<=3 else 2
    return sorted(ans,key=priority)

def pending(left,right,k):
    perms=[]
    for pi in permutations(range(k)):
        if not any(tuple(w[j] for j in pi) in left for w in right):
            perms.append(pi)
    return perms
