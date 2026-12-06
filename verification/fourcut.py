"""Exact four-pole costs and explicit periodic witnesses for the punctured-ring construction."""
from pathlib import Path
from collections import Counter
from itertools import permutations
from verify import (P, LABEL, EXTRA, STARS, incidence, check_coloring, check_even_cover,
                    check_five_flow, public_blocks, make_ring, try_five_cover)
import json,sys
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE/'certificates'))
from check import D,EXTRA as SPREAD,GROUP
from check_interfaces import cyclic_four
def wire():
    es=D['poles']['W8'];adj=incidence(es);out={};opts=[(r,int(t==EXTRA)) for t in STARS|{EXTRA} for r in permutations(t)]
    used=set();order=[]
    while len(order)<8:
        v=max((i for i in adj if i not in order),key=lambda i:(len(used.intersection(adj[i])),-i))
        order.append(v);used.update(adj[v])
    def visit(j,col,cost):
        if j==8:
            w=tuple(col[i] for i in range(len(es)-4,len(es)))
            out[w]=min(cost,out.get(w,100));return
        v=order[j]
        for r,k in opts:
            if all(col.get(i,d)==d for i,d in zip(adj[v],r)):
                visit(j+1,col|dict(zip(adj[v],r)),cost+k)
    visit(0,{},0);counts=Counter()
    for w,c in out.items():
        a,b,d,e=w
        if len(set(w))==4:assert c==0;counts['distinct']+=1;continue
        assert (a,b)==(e,d)
        if a==b:assert c==0;counts['equal']+=1
        elif any({a,b}<=t for t in SPREAD):
            assert c==(8 if a in EXTRA else 2);counts[c]+=1
        else:assert c==0;counts['different lines']+=1
    assert counts=={'distinct':120,'equal':15,'different lines':180,2:24,8:6}
def open_pole(es,cs,removed):
    keep=sorted(set(incidence(es))-set(removed));ids={v:i for i,v in enumerate(keep)};inside=[];ports=[]
    for i,edge in enumerate(es):
        ends=[v for v in edge if v in ids]
        if ends:(inside if len(ends)==2 else ports).append((tuple(ids[v] for v in ends),cs[i],i))
    return inside+ports
def ring():
    root=json.loads((BASE/'witnesses.json').read_bytes());tile=root['ring']
    a,b=public_blocks(tile['base_edges']);ca,cb=tile['A_colors'],tile['B_colors'][0]
    nine=json.loads((BASE/'bounds/nine_covers.json').read_bytes())['R1']['masks']
    fs=tile['base_5_flow'];poles=[]
    for k in (2,3):
        es,cs=make_ring([(a,ca),(b,cb)]*k)
        assert list(map(list,es))==D['graphs']['R'+str(k)]
        d=check_coloring(a,ca);assert len(d)==2
        opened=open_pole(es,cs,d);edge=[e for e,_,_ in opened];col=[c for _,c,_ in opened]
        assert len(check_coloring(edge,col))==2*(k-1)
        assert len({v for (v,),_,_ in opened[-4:]})==4
        ports=[c for _,c,_ in opened[-4:]]
        cycles=try_five_cover(es,cs)[1];nz=fs[:-4]*k+fs[-4:]*k;m=nine[:-4]*k+nine[-4:]*k
        # Order the four ends by their removed endpoint and their original duad.
        def key(item):
            v,c,i=item;return (next(x for x in es[i] if x in d),c)
        opened=opened[:-4]+sorted(opened[-4:],key=key)
        vectors=[(e,c,m[i],cycles[i],nz[i],tuple(es[i])) for e,c,i in opened]
        poles.append(vectors)
        # Reconstruct the source library's three cuts and check which complete periods remain.
        adj=incidence(es);near=[sum(es[i]) for i in adj[0]]
        far=max(set(adj)-{0,*near})
        for ar,removed in ((4,[0,near[0]]),(5,[near[0],0,near[1]]),(6,[0,far])):
            p=open_pole(es,cs,removed)
            assert [list(e) for e,_,_ in p]==D['poles']['R'+str(k)+'/'+str(ar)]
            intact=[]
            for i in range(k):
                A=set(range(102*i,102*i+52));B=set(range(102*i+52,102*(i+1)))
                intact.extend([not A.intersection(removed),not B.intersection(removed)])
            assert any(intact[h] and intact[(h+1)%(2*k)] for h in range(2*k))
    U,V=poles;portcols=[z[1] for z in U[-4:]];assert portcols==[z[1] for z in V[-4:]]
    n=len(incidence([z[0] for z in U]))
    count=0
    for pi in permutations(range(4)):
        f=next((f for f in GROUP if all(portcols[i]==f[portcols[j]] for i,j in enumerate(pi))),None)
        if f is None:continue
        count+=1;es=[z[0] for z in U[:-4]]+[tuple(v+n for v in z[0]) for z in V[:-4]]+[(U[-4+i][0][0],V[-4+j][0][0]+n) for i,j in enumerate(pi)]
        cs=[z[1] for z in U[:-4]]+[f[z[1]] for z in V[:-4]]+portcols
        assert len(check_coloring(es,cs))==6;cyclic_four(es);assert try_five_cover(es,cs)
        if tuple(pi)==(0,1,2,3):
            ms=[z[2] for z in U[:-4]+V[:-4]+U[-4:]];assert all(z.bit_count()==3 for z in ms)
            assert [z[2] for z in U[-4:]]==[z[2] for z in V[-4:]]
            assert all(ms[a]|ms[b]|ms[c]==511 for a,b,c in incidence(es).values())
            dd=set(check_coloring(a,ca))
            flow=[z[4] for z in U[:-4]]+[-z[4] for z in V[:-4]]
            for x,y in zip(U[-4:],V[-4:]):
                h=x[4] if x[5][1] in dd else -x[4]
                j=y[4] if y[5][1] in dd else -y[4]
                assert h==j;flow.append(h)
            check_five_flow(es,flow)
    assert count==8
    print('Exact 345-word cost table, intact incompatible neighbours, and periodic four-cut witnesses verified.')
if __name__=='__main__':wire();ring()
