"""Build obstructions to the ten fixed-cover tests using specified four-vertex claws."""

from collections import defaultdict, deque

from itertools import product

from random import Random

from core import *

from verify import P

def topology(edges, four=False):
    """Compute girth and test all cut-space vectors of weight up to 3 (or 4)."""
    inc = incidence(edges)
    n, m = len(inc), len(edges)
    adj = [[(sum(edges[i])-v,i) for i in inc[v]] for v in range(n)]
    girth = n+1
    for root in range(n):
        dist = {root:0}
        queue = deque([(root,-1)])
        while queue:
            u, incoming = queue.popleft()
            for v, i in adj[u]:
                if i==incoming: continue
                if v not in dist:
                    dist[v]=dist[u]+1
                    queue.append((v,i))
                else:
                    girth=min(girth,dist[u]+dist[v]+1)
        if len(dist)!=n: return 0,0
    depth={0:0}; tree={}; order=[0]
    for u in order:
        for v,i in adj[u]:
            if v not in depth:
                depth[v]=depth[u]+1;tree[v]=u,i;order.append(v)
    columns=[0]*m
    tree_edges={i for u,i in tree.values()}
    for j,e in enumerate(i for i in range(m) if i not in tree_edges):
        u,v=edges[e]; b=1<<j; columns[e]=b
        while u!=v:
            if depth[u]<depth[v]:u,v=v,u
            u,i=tree[u];columns[i]|=b
    inv={s:i for i,s in enumerate(columns)}
    if 0 in inv:return girth,1
    if len(inv)!=m:return girth,2
    stars={frozenset(s) for s in inc.values()}
    pairs=defaultdict(list)
    for i,j in combinations(range(m),2):
        h=columns[i]^columns[j]; k=inv.get(h,-1)
        if k>j and frozenset((i,j,k)) not in stars:return girth,3
        if four:pairs[h].append((i,j))
    if four:
        trivial={frozenset(set(inc[u])^set(inc[v])) for u,v in edges}
        for group in pairs.values():
            for e,f in combinations(group,2):
                if frozenset(e+f) not in trivial:return girth,4
        return girth,5
    return girth,4
