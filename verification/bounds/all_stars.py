"""Small unrestricted BF obstruction synthesis up to S6 using mod-two star fibers."""

from functools import lru_cache

from itertools import permutations

from core import *

ROWS=LINES_SORTED

TARGET=[sum(1<<LABEL.index(d) for d in LABEL if (d&p).bit_count()!=1) for p in PARTS]

@lru_cache(maxsize=1)
def fibers():
    from collections import defaultdict
    hits=defaultdict(list)
    cols=[sum(1<<LABEL.index(d) for d in row) for row in ROWS]
    vals=[0]*(1<<15)
    for x in range(1<<15):
        if x:
            b=x&-x;vals[x]=vals[x^b]^cols[b.bit_length()-1]
        if vals[x]==0 or vals[x] in TARGET:hits[vals[x]].append(x)
    return hits

@lru_cache(maxsize=1)
def moves():
    res=[]
    for pi in permutations(range(6)):
        f={d:sum(1<<pi[i] for i in range(6) if d>>i&1) for d in LABEL}
        res.append(tuple(ROWS.index(frozenset(f[d] for d in s)) for s in ROWS))
    return res

@lru_cache(maxsize=None)
def all_counts(n):
    """Canonical augmentation of multiplicities; orbits contain every labelling."""
    if n<0:return []
    seed=[tuple((x>>j)&1 for j in range(15)) for x in fibers()[0] if x.bit_count()==n]
    for c in all_counts(n-2):
        for j in range(15):
            v=list(c);v[j]+=2;seed.append(tuple(v))
    done=set();result=[]
    for c in seed:
        if bytes(c) not in done:
            result.append(c)
            done.update(bytes(c[i] for i in pi) for pi in moves())
    return result

def options(c):
    support=sum(1<<i for i,x in enumerate(c) if x); par=sum((x%2)<<i for i,x in enumerate(c))
    return [[x for x in fibers()[sig] if x&~support==0 and x<=x^par] for sig in TARGET]

def formula(c, simple=True):
    clauses=[];top=0
    def var():
        nonlocal top
        top+=1;return top
    def xor(lits):
        v=lits[0]
        for w in lits[1:]:
            h=var();clauses.extend(([v,w,-h],[v,-w,h],[-v,w,h],[-v,-w,-h]));v=h
        return v
    lines=[s for s,n in zip(ROWS,c) for _ in range(n)]
    bytype=[[i for i,s in enumerate(lines) if s==t] for t in ROWS]
    tags=[[var() for p in PARTS] for s in lines]
    for j,opts in enumerate(options(c)):
        if not opts:return [[]],[]
        q=[var() for w in opts]; clauses.append(q)
        for t,vs in enumerate(bytype):
            if not vs:continue
            value=xor([tags[v][j] for v in vs])
            for h,z in zip(q,opts):clauses.append([-h,value if z>>t&1 else -value])
        if all(n%2==0 for n in c):clauses.append([-tags[0][j]])
    pairs={};edges=[]
    for d in LABEL:
        vertices=[i for i,s in enumerate(lines) if d in s];at={i:[] for i in vertices}
        for u,v in combinations(vertices,2):
            b=var();edges.append((b,u,v,d));at[u].append(b);at[v].append(b)
            pairs.setdefault((u,v),[]).append(b)
            for j,p in enumerate(PARTS):
                if (d&p).bit_count()==1:
                    a,h=tags[u][j],tags[v][j];clauses.extend(([-b,a,-h],[-b,-a,h]))
        for w in at.values():
            clauses.append(w);clauses.extend([-a,-b] for a,b in combinations(w,2))
    if simple:
        for w in pairs.values():clauses.extend([-a,-b] for a,b in combinations(w,2))
    return clauses,edges
