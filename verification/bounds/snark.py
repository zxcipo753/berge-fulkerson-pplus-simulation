"""Splice a certified uncolourable four-pole into an intact claw construction."""

from collections import defaultdict

from core import *

from verify import P

def tait(edges, pins=None):
    """Exact three-colour decision, including semiedges; fix global S3 at a vertex."""
    inc=incidence(edges)
    neighbors=[set() for _ in edges]
    for ids in inc.values():
        for e in ids:neighbors[e].update(i for i in ids if i!=e)
    nodes=0
    def visit(dom,queue):
        nonlocal nodes
        nodes+=1
        while queue:
            i=queue.pop()
            for j in neighbors[i]:
                if dom[j]&dom[i]:
                    dom[j]^=dom[i]
                    if not dom[j]:return
                    if dom[j].bit_count()==1:queue.append(j)
        i=min((j for j,d in enumerate(dom) if d.bit_count()>1),
              key=lambda j:(dom[j].bit_count(),-sum(dom[e].bit_count()==1 for e in neighbors[j])),default=None)
        if i is None:return dom
        for b in (1,2,4):
            if dom[i]&b:
                child=dom[:];child[i]=b
                result=visit(child,[i])
                if result:return result
    dom=[7]*len(edges)
    ids=next(iter(inc.values())) if pins is None else list(pins)
    for e,b in (zip(ids,(1,2,4)) if pins is None else pins.items()):dom[e]=b
    return visit(dom,list(ids)),nodes

def sever(edges,i,j):
    return [e for h,e in enumerate(edges) if h not in (i,j)]+[(v,) for h in (i,j) for v in edges[h]]
