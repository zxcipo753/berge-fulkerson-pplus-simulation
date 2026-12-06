"""Synthesize all-ten obstructions by star multiplicities and cuts, modulo 24 symmetries."""

from itertools import combinations_with_replacement, product

from functools import lru_cache

from core import *

from boundary import group

from verify import P

NORMAL=[frozenset(LABEL[i] for i,e in enumerate(P) if v in e) for v in range(10)]

def shores():
    rows=[]
    for p in PARTS:
        signature={d for d in LABEL if (d&p).bit_count()!=1}^EXTRA
        cut=next(m for m in range(1<<10) if all(bool((m>>u^m>>v)&1)==(d in signature) for (u,v),d in zip(P,LABEL)))
        rows.append(cut)
    assert len({tuple(row>>v&1 for row in rows) for v in range(10)})==10
    return rows

@lru_cache(maxsize=1)
def normal_perms():
    return [[NORMAL.index(frozenset(f[d] for d in s)) for s in NORMAL] for f in group()]

def distributions(n):
    for defects in range(2,n-8,2):
        total=n-defects
        for odd in (0,1):
            bases=[[1]*10] if odd else [[2]*10]+[[0 if i==j else 2 for i in range(10)] for j in range(10)]
            seen=set()
            for base in bases:
                if sum(base)>total:continue
                for extra in combinations_with_replacement(range(10),(total-sum(base))//2):
                    counts=base[:]
                    for v in extra:counts[v]+=2
                    key=min(tuple(counts[v] for v in perm) for perm in normal_perms())
                    if key in seen:continue
                    seen.add(key)
                    yield key+(defects,)

def formula(counts, simple):
    clauses=[];top=0
    def var():
        nonlocal top
        top+=1;return top
    def parity(lits, target):
        if not lits:
            if target:clauses.append([])
            return
        prev=lits[0]
        for l in lits[1:]:
            q=var()
            clauses.extend(([prev,l,-q],[prev,-l,q],[-prev,l,q],[-prev,-l,-q]))
            prev=q
        clauses.append([prev if target else -prev])
    labels=[];types=[]
    for j,c in enumerate(counts):
        for _ in range(c):
            types.append(j);labels.append(NORMAL[j] if j<10 else EXTRA)
    n=len(labels)
    tags=[[var() for _ in PARTS] for v in range(n)]
    bins=[[v for v,j in enumerate(types) if j==t] for t in range(11)]
    for i,mask in enumerate(shores()):
        offset=None
        if counts[0]%2:toggle=0
        elif 0 in counts[:10]:toggle=(mask>>counts.index(0))&1
        else:toggle=0;offset=var()
        for j,vs in enumerate(bins[:10]):
            lits=[tags[v][i] for v in vs]
            if offset is not None:lits.append(offset)
            parity(lits,(mask>>j&1)^toggle)
        parity([tags[v][i] for v in bins[10]],1)
        if not counts[0]%2:clauses.append([-tags[bins[10][0]][i]])
    pairvars={};duads=[]
    for d in LABEL:
        ends=[v for v in range(n) if d in labels[v]]
        assert len(ends)%2==0
        at={v:[] for v in ends}
        for u,v in combinations(ends,2):
            bit=var();duads.append((bit,u,v,d));at[u].append(bit);at[v].append(bit)
            pairvars.setdefault((u,v),[]).append(bit)
            for i,p in enumerate(PARTS):
                if (p&d).bit_count()==1:
                    a,b=tags[u][i],tags[v][i]
                    clauses.extend(([-bit,-a,b],[-bit,a,-b]))
        for vs in at.values():
            clauses.append(vs)
            clauses.extend([-a,-b] for a,b in combinations(vs,2))
    if simple:
        for vs in pairvars.values():clauses.extend([-a,-b] for a,b in combinations(vs,2))
    return clauses,duads
