"""Independent offline verification. Python 3.10+, standard library, no discovery-script imports."""
from collections import Counter,defaultdict
from functools import reduce
from itertools import combinations,combinations_with_replacement,permutations,product
from operator import xor
from pathlib import Path
import gzip,json
from pure_seed import formula,refutation

R=Path(__file__).resolve().parent
def read(n):
    p=R/n
    return json.loads(gzip.decompress(p.read_bytes()) if n.endswith('.gz') else p.read_bytes())
D=read('inputs.json.gz');P=D['P'];LAB=D['LABEL'];T=frozenset(D['T'])


def inc(es):
    a=defaultdict(list)
    for i,ends in enumerate(es):
        assert len(ends) in (1,2) and len(set(ends))==len(ends)
        for v in ends:a[v].append(i)
    assert all(len(x)==3 for x in a.values())
    return a


def stars(es,c):
    assert len(es)==len(c) and set(c)<=set(LAB)
    return {v:frozenset(c[e] for e in ee) for v,ee in inc(es).items()}


NORMAL=set(stars(P,LAB).values());ALL={frozenset(t) for t in combinations(LAB,3) if reduce(int.__or__,t)==63}
EXTRA=ALL-NORMAL
PERMS=[{d:sum(1<<pi[i] for i in range(6) if d>>i&1) for d in LAB} for pi in permutations(range(6))]
def move_set(s,f):return frozenset(f[d] for d in s)
AUT=[f for f in PERMS if {move_set(s,f) for s in NORMAL}==NORMAL]
GROUP=[f for f in AUT if move_set(T,f)==T]
FRAMES=list(dict((frozenset(s for s in ALL if move_set(s,f) in EXTRA),0) for f in PERMS))


def bf(es,c,plus=True):
    a=stars(es,c);assert set(a.values())<=(NORMAL|{T} if plus else ALL)
    return sorted(v for v,s in a.items() if s not in NORMAL)


def five(es,m):
    assert len(es)==len(m) and all(0<x<32 and x.bit_count()==2 for x in m)
    assert all(not reduce(xor,(m[i] for i in ee)) for ee in inc(es).values())


def grp(es,selected):
    n=len(inc(es));adj=[[] for _ in range(n)]
    for i,(u,v) in enumerate(es):
        if selected>>i&1:adj[u].append(v);adj[v].append(u)
    g=[-1]*n
    for v in range(n):
        if g[v]>=0:continue
        g[v]=v;q=[v]
        for x in q:
            for y in adj[x]:
                if g[y]<0:g[y]=v;q.append(y)
    return g


def census():
    vstars=[sum(1<<e for e in t) for t in inc(P).values()]
    even=[r for r in range(1,1<<15) if all((r&s).bit_count()%2==0 for s in vstars)]
    assert len(even)==63
    digit=lambda r:sum(1<<(3*i) for i in range(15) if r>>i&1)
    ds={r:digit(r) for r in even};target=2*digit(32767)
    parts={}
    for k in range(1,4):
        lookup=defaultdict(list)
        for t in combinations_with_replacement(even,k):lookup[sum(ds[r] for r in t)].append(t)
        parts[k]=lookup
    given=read('templates.json');allfive=[]
    for k in range(3,7):
        got={tuple(sorted(a+b)) for key,left in parts[k//2].items() for a in left for b in parts[k-k//2].get(target-key,())}
        assert len(got)==len(given[str(k)]) and got=={tuple(sorted(t)) for t in given[str(k)]}
        if k==5:allfive=given['5']
    assert [len(given[str(k)]) for k in range(3,7)]==[0,0,50,2]
    axes=Counter();types=Counter()
    for cv in allfive:
        m=[sum(1<<j for j,r in enumerate(cv) if r>>i&1) for i in range(15)];five(P,m)
        s=reduce(xor,m);w=s.bit_count()
        assert all(reduce(xor,(m[LAB.index(d)] for d in t))==(s if t in EXTRA else 0) for t in ALL)
        a=frozenset(d for d,c in zip(LAB,m) if (c^s).bit_count()==2);types[tuple(sorted(x.bit_count() for x in cv))]+=1
        opts=LAB if w==2 else [q for q in range(32) if q.bit_count()==3]
        q,=[j for j in opts if a=={d for d in LAB if (j&d).bit_count()==1}]
        axes[w,q]+=1
        if w==2:
            odd=[r for r in cv if r.bit_count()%2];common=odd[0]&odd[1]
            assert common.bit_count()==1 and LAB[common.bit_length()-1] in next(t for t in EXTRA if q in t)-{q}
        else:assert len(a)==9 and len(set(grp(P,sum(1<<LAB.index(d) for d in a))))==1
    assert len(axes)==25 and set(axes.values())=={2}
    assert types=={(5,5,6,6,8):30,(5,5,5,6,9):20}
    # All single H_q masks on P. Only the two companion duads can receive mask 12.
    for q in LAB:
        h=sum(1<<i for i,d in enumerate(LAB) if (q&d).bit_count()==1)
        candidates={frozenset(LAB[e] for e in range(15) if a&b&(1<<e)) for t in allfive for a,b in combinations(t,2) if a^b==h}
        pair=next(s for s in EXTRA if q in s)-{q}
        assert candidates=={pair,*[frozenset({d}) for d in pair]}
    return allfive


def cube_tests():
    for name,expected in [('k33',{0:60,1:24,5:6}),('cube',{0:60,1:30})]:
        z=read(name+'.json');es=z['edges'];adj=inc(es);patterns={}
        for r in z['models']:
            assert r['word']==r['colors'][-3:] and len(bf(es,r['colors']))==r['cost']
        # Independent elimination: select an unassigned vertex with most pinned edges, try all local bijections.
        opts=[(v,int(s==T)) for s in NORMAL|{T} for v in permutations(s)]
        count=0
        def walk(remaining,assign,cost):
            nonlocal count
            if not remaining:
                count+=1;w=tuple(assign[e] for e in range(len(es)-3,len(es)))
                patterns[w]=min(cost,patterns.get(w,100));return
            v=max(remaining,key=lambda x:(sum(e in assign for e in adj[x]),-x))
            for w,c in opts:
                if all(assign.get(e,m)==m for e,m in zip(adj[v],w)):
                    walk(remaining-{v},assign|dict(zip(adj[v],w)),cost+c)
        walk(set(adj),{},0)
        assert len(patterns)==90 and Counter(patterns.values())==expected and count==z['leaves']
        assert patterns=={tuple(w['word']):w['cost'] for w in z['models']}
    s=next(t for t in EXTRA if t!=T)
    for k in (1,3,5):
        fits=[]
        for ts in combinations_with_replacement(NORMAL|{T},k):
            occ=Counter(d for t in ts for d in t)
            if all(occ[d]%2==(d in s) for d in LAB):fits.append(ts)
        assert len(fits)==int(k==5)
        if fits:
            ts=fits[0];adj=[{j for j,t in enumerate(ts) if i!=j and t&ts[i]} for i in range(5)]
            u=[i for i in range(5) if len(adj[i])==3];v=set(range(5))-set(u)
            assert len(u)==2 and all(adj[i]==v for i in u) and all(adj[j]==set(u) for j in v)


def linear_rows(es,c):
    vertex=[sum(1<<i for i in ids) for v,ids in sorted(inc(es).items())]
    flows={};cuts={}
    for x in range(32):
        h=sum(1<<i for i,d in enumerate(c) if ((x.bit_count()+(x&d).bit_count())&1))
        flows[x]=h;parts=defaultdict(int)
        for group,bits in zip(grp(es,h),vertex):parts[group]^=bits
        cuts[x]=list(parts.values())
    return flows,cuts


def possible(a,b,z):
    pivots={}
    for right,rows in ((False,a),(True,b)):
        for t in rows:
            vec=t&z;v=(vec<<1)|int(right and vec.bit_count()%2)
            while v>1:
                k=v.bit_length()
                if k not in pivots:pivots[k]=v;break
                v^=pivots[k]
            if v==1:return False
    return True


def test_pair(es,fc,u,v):
    f,c=fc;return possible(c[u],c[v],((1<<len(es))-1)^(f[u]|f[v]))


def switch(es,c,sw):
    q,ids=sw;live=sum(1<<i for i,d in enumerate(c) if (q&d).bit_count()==1)
    group=grp(es,live);g=group[es[ids[0]][0]]
    assert sorted(ids)==[i for i,(u,v) in enumerate(es) if live>>i&1 and group[u]==g]
    out=c.copy()
    for e in ids:out[e]^=q
    bf(es,out,False);return out


def anchor_counts(es,c):
    ss=stars(es,c);ans=[]
    for bad in FRAMES:
        ds=[v for v,s in ss.items() if s in bad];ok=0
        for q in LAB:
            g=grp(es,sum(1<<i for i,d in enumerate(c) if (q&d).bit_count()==1))
            ok+=all(v%2==0 for v in Counter(g[d] for d in ds).values())
        ans.append(ok)
    return ans


def fixed_axis(es,cs,q,five_layers):
    five(es,five_layers)
    assert all((m&3).bit_count()%2==((q&d).bit_count()%2) for d,m in zip(cs,five_layers))


def samples():
    src=read('residual_colors.json');tests=read('residual_tests.json');kem=read('kempe_residuals.json');fixed=read('fixed_duads.json')
    assert len(src)==len(tests)==len(fixed)==463
    good=Counter()
    for i,((n,cs),t) in enumerate(zip(src,tests)):
        es=D['graphs'][n];bf(es,cs,False);fc=linear_rows(es,cs)
        counts=anchor_counts(es,cs);good['raw0']+=bool(counts[0]);good['raw6']+=any(counts)
        p=t['pair']
        if p:assert test_pair(es,fc,*p);good['pair']+=1
        else:
            assert not any(test_pair(es,fc,u,v) for u in range(32) for v in range(u,32))
            rec=kem[str(i)]['result'];c=cs
            for sw in rec['moves']:c=switch(es,c,sw)
            sol=rec['solution'];a,b=sol['pair'];f,_=linear_rows(es,c);m=sol['five'];five(es,m)
            assert all(((x&3).bit_count()%2,(x&12).bit_count()%2)==(f[a]>>j&1,f[b]>>j&1) for j,x in enumerate(m))
            good[len(rec['moves'])]+=1
        r=fixed[str(i)];fixed_axis(es,cs,r['q'],r['five'])
    assert good=={'raw0':1,'raw6':4,'pair':417,1:45,2:1}
    assert Counter(r['q'] for r in fixed.values())=={3:426,5:33,6:4}
    print('463 fixed covers verified',dict(good))


def pin_is_impossible(es,c,q,pin):
    """Complete triangle-colour CSP by edge domains with independent arc propagation."""
    adj=inc(es);cross=[(q&d).bit_count()==1 for d in c]
    dom=[{m for m in range(32) if m.bit_count()==2 and bool((m&3).bit_count()%2)==yes} for yes in cross]
    dom[pin]&={3}
    def exists(dom):
        change=True
        while change:
            change=False
            for a,b,d in adj.values():
                rows=[(x,y,x^y) for x in dom[a] for y in dom[b] if x^y in dom[d]]
                if not rows:return False
                for j,e in enumerate((a,b,d)):
                    keep={r[j] for r in rows}
                    if keep!=dom[e]:dom[e]=keep;change=True
        e=min((e for e in range(len(es)) if len(dom[e])>1),key=lambda e:len(dom[e]),default=None)
        if e is None:return True
        for x in dom[e]:
            nxt=dom.copy();nxt[e]={x}
            if exists(nxt):return True
        return False
    return not exists(dom)


def gsig(es,cs):return [list(map(list,es)),list(cs)]
def splice(left,u,right,v):
    out=[];ss=[];off=0
    for (es,cs),x in ((left,u),(right,v)):
        names={a:off+j for j,a in enumerate(sorted(set(inc(es))-{x}))};off+=len(names);side={}
        for (a,b),c in zip(es,cs):
            if x==a or x==b:side[c]=names[a+b-x]
            else:out.append(([names[a],names[b]],c))
        ss.append(side)
    assert ss[0].keys()==ss[1].keys() and len(ss[0])==3
    out.extend(([ss[0][c],ss[1][c]],c) for c in sorted(ss[0]))
    return gsig(*zip(*out))


def ex(n):return gsig(D['keys'][n]['edges'],D['keys'][n]['colors'])
def packet(rec):return gsig(rec['edges'],rec['colors'])


def small_barrier():
    rec=read('small_all_axes.json');es,cs=packet(rec['base']);off=10
    assert not bf(es,rec['pure']);five(es,rec['base']['five'])
    for ends,d in zip(P,LAB):
        size=6 if d in T else 10
        V=set(range(off,off+size));b=[i for i,e in enumerate(es) if len(V.intersection(e))==1]
        assert len(b)==2 and {cs[i] for i in b}=={d} and {v for i in b for v in es[i] if v not in V}==set(ends)
        if d in T:
            for i in b:
                v,=V.intersection(es[i]);assert stars(es,cs)[v]==T
        else:
            for n in (off,off+5):
                part=set(range(n,n+5));cut=[i for i,e in enumerate(es) if len(part.intersection(e))==1]
                assert len(cut)==3 and frozenset(cs[i] for i in cut)==next(s for s in EXTRA if d in s)
                assert len(set(cut)&set(b))==1
        off+=size
    assert off==148 and len(bf(es,cs))==30
    seed=(D['graphs']['PCCE52-a'],D['initial'])
    assert splice([es,cs],0,seed,rec['vertex'])==packet(rec['nonP'])
    e,c=packet(rec['nonP']);five(e,rec['nonP']['five'])
    assert len(inc(e))==198 and len(bf(e,c))==32 and len(bf(e,rec['optimal']))==2
    assert all(len({tuple(sorted(k)) for k in edge})==len(edge) for edge in (e,es))


def extra_tests():
    e,c=ex('P+20');pals={frozenset(move_set(s,f) for s in NORMAL|{T}) for f in PERMS}
    full=0;possible_moves=0
    for q in LAB:
        live=sum(1<<i for i,d in enumerate(c) if (d&q).bit_count()==1);groups=grp(e,live)
        for g in {groups[a] for i,(a,b) in enumerate(e) if live>>i&1}:
            ids=[i for i,(a,b) in enumerate(e) if live>>i&1 and groups[a]==g]
            cs=switch(e,c,[q,ids]);full+=1
            if any(set(stars(e,cs).values())<=s for s in pals):
                assert len(ids)==live.bit_count();possible_moves+=1
    assert (full,possible_moves)==(30,2)
    sol=read('kempe20.json')['False']['result'];out=switch(e,c,sol['moves'][0]);five(e,sol['solution']['five'])
    assert sol['solution']['frame']==0
    cv=read('templates.json')['5'][sol['solution']['template']]
    lut={d:sum(1<<j for j,t in enumerate(cv) if t>>i&1) for i,d in enumerate(LAB)}
    s=reduce(xor,(lut[d] for d in T));assert all(m^lut[d] in (0,s) for m,d in zip(sol['solution']['five'],out))
    for name,number in [('BF16',12),('P+20',0),('P+40',20),('snark58',20)]:
        es,cs=ex(name);a=anchor_counts(es,cs);assert 2*a[0]==number
        if not number:assert not any(a)
    z=read('missing_obstruction.json');f=dict(zip(LAB,z['move']));assert f in GROUP
    rec=read('missing_lines.json')['P+20'];yes=set()
    for sq,flow in rec.items():
        q=int(sq);ss=next(s for s in EXTRA if q in s)-{q};kept=[d not in ss for d in c]
        if isinstance(flow,list):
            assert all(bool(x)==k and x in (0,1,2,3) for x,k in zip(flow,kept))
            assert all(reduce(xor,(flow[i] for i in t))==0 for t in inc(e).values());yes.add(q);continue
        assert flow is False
        dom=[{1,2,3} if k else {0} for k in kept]
        def klein(dom):
            changed=True
            while changed:
                changed=False
                for a,b,h in inc(e).values():
                    legal=[(x,y,x^y) for x in dom[a] for y in dom[b] if x^y in dom[h]]
                    if not legal:return False
                    for j,i in enumerate((a,b,h)):
                        values={r[j] for r in legal}
                        if values!=dom[i]:dom[i]=values;changed=True
            i=next((i for i,d in enumerate(dom) if len(d)>1),None)
            if i is None:return True
            for x in dom[i]:
                nxt=dom.copy();nxt[i]={x}
                if klein(nxt):return True
            return False
        assert not klein(dom)
    assert not yes.intersection(f[q] for q in yes)
    left=ex('P+20');right=(e,[f[d] for d in c])
    core=splice(left,bf(*left)[-1],right,bf(*right)[0]);assert core==packet(z['core'])
    seed=(D['graphs']['PCCE52-a'],D['initial']);g=splice(core,bf(*core)[-1],seed,bf(*seed)[0])
    assert g==packet(z['nonP']) and len(bf(*g))==2 and len(inc(g[0]))==88;five(g[0],z['nonP']['five'])


def cells():
    es,c=ex('P+20');pins=[(1,40),(1,3),(0,17),(0,12)]
    assert all(pin_is_impossible(es,c,q,e) for e,q in pins)
    x=read('all_axes.json');gg=gsig(P,LAB)
    for i,j,images in x['steps']:
        f=dict(zip(LAB,images));assert f in GROUP and (j==1 if LAB[i] in T else j==0)
        ge,gc=gg;shift=len(inc(ge));right=[f[d] for d in c];assert gc[i]==right[j]
        a,b=ge[i];u,v=es[j]
        gg=gsig(ge[:i]+ge[i+1:]+[[a+shift,b+shift] for k,(a,b) in enumerate(es) if k!=j]+[[a,u+shift],[b,v+shift]],
                gc[:i]+gc[i+1:]+right[:j]+right[j+1:]+[gc[i]]*2)
    assert gg==packet(x['base'])
    seed=gsig(D['graphs']['PCCE52-a'],D['initial']);u,v=x['seed_ports']
    assert splice(gg,u,seed,v)==packet(x['nonP'])
    for n,order,defects in [('base',310,30),('nonP',360,32)]:
        e,d=packet(x[n]);five(e,x[n]['five']);assert len(inc(e))==order and len(bf(e,d))==defects
        assert len({tuple(sorted(edge)) for edge in e})==len(e)
    g=ex('P+20');u=next(v for v in range(20) if v not in bf(*g))
    v=next(v for v,s in stars(P,LAB).items() if s==stars(*g)[u]);g=splice(g,u,(P,LAB),v)
    pieces=read('projection_blocks.json')
    for rec in pieces:five(rec['edges'],rec['five'])
    for side in list(map(packet,pieces))+[seed]:g=splice(g,bf(*g)[-1],side,bf(*side)[0])
    while True:
        e,c=g;pair=next((p for p,ct in sorted(Counter(tuple(sorted(x)) for x in e).items()) if ct>1),None)
        if pair is None:break
        u=pair[0];s=sorted(stars(e,c)[u]);assert frozenset(s) in NORMAL
        g=splice(g,u,([(i,3+j) for i in range(3) for j in range(3)],[s[(i+j)%3] for i in range(3) for j in range(3)]),0)
    cell=read('chain_cell.json');assert g==packet(cell);e,c=g;ds=bf(e,c);assert ds==[17,381]
    assert len(inc(e))==466 and len(set(grp(e,(1<<len(e))-1)))==1 and not any(set(x)==set(ds) for x in e)
    fc=linear_rows(e,c);assert not any(test_pair(e,fc,a,b) for a in range(32) for b in range(a,32))
    for q in LAB:
        groups=grp(e,sum(1<<i for i,d in enumerate(c) if (q&d).bit_count()==1))
        assert groups[ds[0]]!=groups[ds[1]]
    five(e,cell['five']);r=read('cell_single.json');assert r['q']==3;fixed_axis(e,c,3,r['five'])
    refutation(formula(seed[0],P),read('pure_seed_rup.json.gz'))
    print('310/360 all-axis obstruction and 466-vertex chain cell verified')


def main():
    assert len(AUT)==120 and len(GROUP)==24 and len(FRAMES)==6
    assert len({tuple(f[LAB[e]] for e in inc(P)[0]) for f in AUT})==60
    census();cube_tests();print('Petersen census, minimum five- and seven-vertex simulators verified')
    samples();cells();small_barrier();extra_tests();print('148/198 structural obstruction, 88-vertex deletion obstruction and Kempe checks verified')


if __name__=='__main__':main()
