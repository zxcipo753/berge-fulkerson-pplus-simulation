"""Offline verification of the ordered joins, port spectra, and individual layer differences."""
import sys,json
from collections import defaultdict,Counter
from itertools import combinations,permutations
from pathlib import Path
from functools import reduce
from operator import xor
R=Path(__file__).resolve().parent
bank=R.parent/'certificates'
sys.path.insert(0,str(bank))
from check import D,T,LAB,NORMAL,GROUP,bf,five,inc,read,grp,stars
from check_interfaces import join_graph,cyclic_four
letters=sorted(LAB)
def load(n):return json.loads((R/n).read_bytes())
def ordered():
    covers=load('resolved.json');embeddings=load('join_blocks.json');rows=read('direct_joins.json');ids={r['index'] for r in read('join_topology.json')}
    assert ids==set(map(int,covers)) and len(ids)==14 and len(rows)==323
    sizes=[];orders=[]
    for j in sorted(ids):
        r=rows[j];w=covers[str(j)];assert all(r[key]==w[key] for key in ('a','b','pi'))
        es=join_graph(D['poles'][r['a']],D['poles'][r['b']],r['pi'])
        assert es==w['edges'] and w['n']==len(inc(es))
        assert bf(es,w['colors'])==w['defects'];cyclic_four(es)
        copy_maps=embeddings[str(j)];claimed=w['blocks'];assert len(copy_maps)==claimed and 13<=claimed<=22
        used=set();reference=[edge for edge in D['poles']['W8'] if len(edge)==2]
        for mapping in copy_maps:
            vertices=set(mapping);assert len(vertices)==8 and not used&vertices;used.update(vertices)
            expected={tuple(sorted(mapping[v] for v in edge)) for edge in reference}
            assert expected=={tuple(sorted(e)) for e in es if set(e)<=vertices}
            assert sum(len(set(e)&vertices)==1 for e in es)==4
        sizes.append(w['n']);orders.append(len(w['defects']))
    assert (min(sizes),max(sizes),min(orders),max(orders))==(134,218,16,32)
    pure=load('pure_joins.json');assert set(map(int,pure))==ids
    for j,row in pure.items():assert bf(covers[j]['edges'],row)==[]
    print('All fourteen ordered joins have checked pure Petersen colourings.')
def states(es,k):
    # The zero columns are bridges, equal nonzero columns give two-edge cuts.
    adj=inc(es);n=len(adj);inner=es[:-k];ports=[v for v, in es[-k:]]
    aa=[[] for _ in range(n)]
    for i,(u,v) in enumerate(inner):aa[u].append((v,i));aa[v].append((u,i))
    dad={0:None};order=[0];tree=set()
    for u in order:
        for v,i in aa[u]:
            if v not in dad:dad[v]=u,i;order.append(v);tree.add(i)
    assert len(order)==n
    sig=[0]*len(inner);bal=[0]*n
    for i,(u,v) in enumerate(inner):
        if i not in tree:sig[i]=1<<i;bal[u]^=1<<i;bal[v]^=1<<i
    for v in reversed(order[1:]):
        u,i=dad[v];sig[i]=bal[v];bal[u]^=bal[v]
    groups=defaultdict(list)
    for i,s in enumerate(sig):groups[s].append(i)
    cuts=[(i,) for i in groups[0]]
    cuts.extend(ab for row in groups.values() for ab in combinations(row,2))
    out=set()
    for cut in cuts:
        comps=[];seen=set()
        for v in order:
            if v in seen:continue
            q=[v];seen.add(v)
            for u in q:
                for b,i in aa[u]:
                    if i not in cut and b not in seen:seen.add(b);q.append(b)
            comps.append(set(q))
        for mask in range(1,(1<<len(comps))-1):
            X=set.union(*(a for i,a in enumerate(comps) if mask>>i&1))
            h=sum((u in X)!=(v in X) for u,v in inner)
            if h==len(cut):out.add((h,sum(1<<j for j,v in enumerate(ports) if v in X)))
    return out
def interfaces():
    data=load('extended_ports.json')
    names0=['PCCE52-a','PCCE52-b','hog-57280-68','putman-112-main','putman-112-d3','R1','R2','R3']
    assert set(data)=={n+'/'+str(k) for n in names0 for k in (4,5,6)}|{'Q35a'}
    output=[];forced_n=forced_c=0
    for k in (4,5,6):
        ps={n:D['poles'][n] for n,r in data.items() if r['k']==k}
        supports={};raw={};small={};repeat={}
        for n,es in ps.items():
            ws=[]
            for row in data[n]['models']:
                c=[letters[int(d,16)] for d in row];bf(es,c);ws.append(tuple(c[-k:]))
            raw[n]=set(ws);supports[n]={tuple(f[d] for d in w) for w in ws for f in GROUP}
            small[n]=states(es,k);repeat[n]=[(i,j) for i,j in combinations(range(k),2) if es[-k+i]==es[-k+j]]
            # A cut confined to one pole is present in every joining. Prove absence by one explicit cyclically four-connected completion.
            if repeat[n]:
                assert n=='hog-57280-68/6'
                cyclic_four(load('resolved.json')['229']['edges'])
                assert load('resolved.json')['229']['a']==n
            else:cyclic_four(join_graph(es,es,range(k)))
        good=total=nonsimple=0;names=list(ps)
        for i,a in enumerate(names):
            for b in names[i:]:
                for pi in permutations(range(k)):
                    assert any(tuple(w[j] for j in pi) in supports[a] for w in raw[b])
                    total+=1
                    forced=any(n.split("/")[0] in ("R2","R3") for n in (a,b))
                    forced_n+=int(forced)
                    simple=not any(ps[b][-k+pi[x]]==ps[b][-k+pi[y]] for x,y in repeat[a])
                    if not simple:nonsimple+=1;continue
                    bad=any(h+t<=3 and (x^sum(1<<j for j in range(k) if y>>pi[j]&1)).bit_count()<=3-h-t
                            for h,x in small[a] for t,y in small[b])
                    if not bad:good+=1;forced_c+=int(forced)
        output.append((k,total,good,nonsimple))
    assert output==[(4,864,864,0),(5,5400,5400,0),(6,25920,25736,48)]
    assert forced_n==forced_c==13200
    print('Joins with an intact incompatible pair, total and cyclically four-connected:',forced_n,forced_c)
    print('Ports / labelled joins / simple cyclically four-connected / nonsimple:',output)
    return output
def certify_flow(es,c,q,row):
    m=list(bytes.fromhex(row));five(es,m)
    H=[(q&d).bit_count()==1 for d in c];assert [bool((x&3).bit_count()%2) for x in m]==H
    h=sum(1<<i for i,b in enumerate(H) if b);component=grp(es,h)
    zeros=[i for i,v in enumerate(m) if v==3];ends=[u for i in zeros for u in es[i]]
    assert len(set(ends))==len(ends) and all(v%2==0 for v in Counter(component[u] for u in ends).values())
    klein=[((v>>2)&3)^(3 if v&16 else 0) for v in m]
    assert [v==0 for v in klein]==[v==3 for v in m]
    assert all(reduce(xor,(klein[i] for i in triple))==0 for triple in inc(es).values())
    return m
def individual():
    base=json.loads((R.parent/'witnesses.json').read_bytes())
    examples={n:(r['edges'],r['colors']) for n,r in base['graphs'].items() if r['defects']}
    u=read('missing_obstruction.json')['nonP'];v=read('small_all_axes.json');w=read('chain_cell.json')
    examples.update(joined88=(u['edges'],u['colors']),joined198=(v['nonP']['edges'],v['optimal']),cell466=(w['edges'],w['colors']))
    states=load('axes_witnesses.json');aligned=load('cell_aligned.json')
    assert set(examples)==set(states) and len(states)==8
    for n,(es,c) in examples.items():
        assert len(bf(es,c))==2 and set(map(int,states[n]))==set(LAB)
        for q in LAB:certify_flow(es,c,q,states[n][str(q)])
    es,c=examples['cell466'];adj=inc(es);v,w=bf(es,c)
    assert set(map(int,aligned))==set(LAB)
    for q in LAB:
        m=certify_flow(es,c,q,aligned[str(q)])
        a,b=[{c[e]:m[e] for e in adj[x]} for x in (v,w)]
        assert any(all(sum(1<<p[j] for j in range(5) if b[t]>>j&1)==a[t] for t in a) for p in permutations(range(5)) if set(p[:2])=={0,1})
    print('Eight double-defect covers, all fifteen axes each; all fifteen cell transitions align.')
if __name__=='__main__':
    assert __debug__;ordered();interfaces();individual()
