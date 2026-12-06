"""Independent pure-colouring decisions for the five reference graphs, using verified local tables."""
from pathlib import Path
from itertools import permutations
from functools import lru_cache
from operator import or_
from functools import reduce
import json,sys
R=Path(__file__).resolve().parent
sys.path.insert(0,str(R.parent/'certificates'))
from check import D,LAB,NORMAL,inc,AUT
LABELS=sorted(LAB);ORD={d:i for i,d in enumerate(LABELS)}
TRIPLES=[tuple(ORD[d] for d in t) for s in NORMAL for t in permutations(s)]
def language(es,vertices):
    inner=[i for i,e in enumerate(es) if set(e)<=vertices]
    ports=[i for i,e in enumerate(es) if len(set(e)&vertices)==1]
    assert len(ports)==4 and len(vertices)==8
    adj=inc(es);order=[];past=set();table=set()
    while len(order)<8:
        v=max(vertices-set(order),key=lambda v:(len(past.intersection(adj[v])),-v))
        order.append(v);past.update(adj[v])
    def walk(j,colors):
        if j==8:table.add(tuple(colors[e] for e in ports));return
        edges=adj[order[j]]
        for word in TRIPLES:
            if all(colors.get(i,c)==c for i,c in zip(edges,word)):
                walk(j+1,colors|dict(zip(edges,word)))
    walk(0,{});return ports,sorted(table)
def satisfiable(es,sets):
    covered=set();tables=[]
    for a in sets:
        vs=set(a);assert not vs&covered;covered.update(vs)
        tables.append(language(es,vs))
    rest=[v for v in sorted(inc(es)) if v not in covered];assert rest
    # Aut(P) is transitive on ordered ordinary stars.
    root=TRIPLES[0]
    assert {tuple(ORD[f[LABELS[j]]] for j in root) for f in AUT}==set(TRIPLES)
    tables.extend((inc(es)[v],[root] if v==rest[0] else TRIPLES) for v in rest)
    rel=[];neighbors={};allrows=[]
    for j,(edges,words) in enumerate(tables):
        columns=[[0]*15 for i in edges]
        for l,w in enumerate(words):
            for i,d in enumerate(w):columns[i][d]|=1<<l
        rel.append((edges,columns));allrows.append((1<<len(words))-1)
        for e in edges:neighbors.setdefault(e,set()).add(j)
    def dfs(dom,rows,queue):
        while queue:
            j=queue.pop();edges,cols=rel[j];m=rows[j]
            for e,c in zip(edges,cols):
                a=dom[e]
                if a!=32767:m&=reduce(or_,(c[i] for i in range(15) if a>>i&1),0)
                if not m:return False
            rows[j]=m
            for e,c in zip(edges,cols):
                a=sum(1<<i for i,r in enumerate(c) if r&m)
                if a!=dom[e]:
                    dom[e]=a;queue.update(neighbors[e]-{j})
        best=min((e for e in neighbors if dom[e].bit_count()>1),key=lambda e:(dom[e].bit_count(),e),default=None)
        if best is None:return True
        z=dom[best]
        while z:
            b=z&-z;z-=b;d=dom[:];d[best]=b
            if dfs(d,rows[:],neighbors[best].copy()):return True
        return False
    return dfs([32767]*len(es),allrows,set(range(len(tables))))
def main():
    sets=json.loads((R/'seed_blocks.json').read_bytes());assert len(sets)==5
    for n,blocks in sets.items():assert not satisfiable(D['graphs'][n],blocks)
    print('Five independent pure-palette exclusions verified.')
if __name__=='__main__':main()
