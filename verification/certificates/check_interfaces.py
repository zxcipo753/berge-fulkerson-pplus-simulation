"""Verify the fine boundary languages, serial closure and joined witnesses from the bundled inputs."""
from check import *
from functools import lru_cache

letters=sorted(LAB);idx={d:j for j,d in enumerate(letters)}
def pack(w):
    a=0
    for digit in w:a=(a<<4)+digit
    return a


@lru_cache(maxsize=3)
def words(k):
    seen={};reps=[]
    acts=[[idx[f[d]] for d in letters] for f in GROUP]
    for p in product(range(15),repeat=k-1):
        end=reduce(xor,(letters[i] for i in p),63 if k%2 else 0)
        if end not in idx:continue
        w=p+(idx[end],)
        if pack(w) in seen:continue
        j=len(reps);reps.append(w)
        for f in acts:seen[pack(f[x] for x in w)]=j
    return reps,seen


def supports(rec,es):
    k=rec['k'];lookup=words(k)[1];out=set()
    def put(w):out.add(lookup[pack(idx[d] for d in w)])
    for model in rec['pplus']:
        a=[letters[int(c,16)] for c in model];bf(es,a);put(a[-k:])
    for model in rec['tait']:
        a=[int(c) for c in model];assert len(a)==len(es)
        assert all({a[e] for e in ids}=={0,1,2} for ids in inc(es).values())
        for t in NORMAL|{T}:
            for v in permutations(t):put([v[i] for i in a[-k:]])
    return out


def exact_search(es,k):
    adj=inc(es);answers=set();reps,lookup=words(k)
    ordered=[t for s in NORMAL|{T} for t in permutations(s)]
    root=[t for t in ordered if t==min(tuple(f[x] for x in t) for f in GROUP)]
    used=set();vs=set(adj);plan=[]
    while vs:
        v=max(vs,key=lambda v:(sum(i in used for i in adj[v]),sum(len(es[i])==2 for i in adj[v]),-v))
        ed=sorted(adj[v],key=lambda i:i not in used);n=sum(i in used for i in ed)
        valid=defaultdict(list)
        for t in (root if not plan else ordered):valid[t[:n]].append(t[n:])
        plan.append((ed[:n],ed[n:],valid));vs.remove(v);used.update(ed)
    cols=[None]*len(es)
    def go(j):
        if j==len(plan):answers.add(lookup[pack(idx[d] for d in cols[-k:])]);return
        pinned,free,opts=plan[j]
        for vals in opts.get(tuple(cols[e] for e in pinned),()):
            for e,d in zip(free,vals):cols[e]=d
            go(j+1)
    go(0);return answers


def feasible(es,word):
    # Atom domains and star arcs. Two compatible disjoint duads determine the third.
    a=inc(es);adj=[set() for _ in es]
    for ids in a.values():
        for e in ids:adj[e].update(set(ids)-{e})
    local=[sum(1<<i for i,c in enumerate(letters) if c!=d and any({c,d}<=t for t in NORMAL|{T})) for d in letters]
    @lru_cache(None)
    def compatible(mask):
        return reduce(int.__or__,[local[j] for j in range(15) if mask>>j&1],0)
    start=[32767]*len(es);k=len(word)
    for e,x in enumerate(word,len(es)-k):start[e]=1<<x
    def search(dom,queue):
        while queue:
            i=queue.pop();possible=compatible(dom[i])
            for j in adj[i]:
                m=dom[j]&possible
                if not m:return False
                if dom[j]!=m:dom[j]=m;queue.append(j)
        var=min((e for e in range(len(es)) if dom[e].bit_count()>1),key=lambda e:dom[e].bit_count(),default=None)
        if var is None:return True
        m=dom[var]
        while m:
            one=m&-m;m^=one;nxt=dom[:];nxt[var]=one
            if search(nxt,[var]):return True
        return False
    return search(start,list(range(len(es)-k,len(es))))


def bits(S):return sum(1<<j for j in S)
def join_graph(a,b,p):
    k=len(p);n=len(inc(a))
    return a[:-k]+[[u+n for u in edge] for edge in b[:-k]]+[[a[-k+i][0],n+b[-k+j][0]] for i,j in enumerate(p)]


def cyclic_four(es):
    # Construct fundamental cycles from a different spanning tree. In a cubic graph
    # a connected acyclic shore of a three-cut is a single vertex.
    adj=inc(es);n=len(adj);par=[-1]*n;path=[0]*n;par[0]=0;queue=[0];tree=set()
    for u in queue:
        for e in reversed(adj[u]):
            v=sum(es[e])-u
            if par[v]<0:
                par[v]=u;path[v]=path[u]|(1<<e);tree.add(e);queue.append(v)
    assert len(queue)==n and len({tuple(sorted(t)) for t in es})==len(es)
    sig=[0]*len(es)
    for e,(u,v) in enumerate(es):
        if e in tree:continue
        cycle=path[u]^path[v]^(1<<e)
        while cycle:
            bit=cycle&-cycle;cycle^=bit;sig[bit.bit_length()-1]|=1<<e
    assert 0 not in sig and len(set(sig))==len(es)
    where={s:i for i,s in enumerate(sig)};trivial={frozenset(ids) for ids in adj.values()}
    for i,j in combinations(range(len(es)),2):
        h=where.get(sig[i]^sig[j])
        assert h is None or frozenset((i,j,h)) in trivial


def closure(record,masks):
    cert=read('serial_closure.json');M=cert['minimal'];assert len(M)==len(set(M))==51
    assert all(not (s!=t and s&t==s) for s in M for t in M)
    assert all(any(masks[n]&s==s for s in M) for n in ('A52','B50'))
    assert all(any(s&z==s for s in M) and z&masks[n]==z for n,z in cert['inputs'].items())
    reps,lookup=words(4);members=lambda m:[j for j in range(80) if m>>j&1]
    for p in permutations(range(4)):
        perm=[lookup[pack(w[i] for i in p)] for w in reps]
        for m in M:assert bits(perm[j] for j in members(m)) in M
    # Match raw middle labels, then take the canonical orbit of each exterior word.
    L=defaultdict(list);Rt=defaultdict(list)
    for w,i in lookup.items():L[w&255].append((w>>8,i));Rt[w>>8].append((w&255,i))
    table=[[0]*80 for _ in range(80)]
    for middle,ls in L.items():
        for a,i in ls:
            for b,j in Rt[middle]:table[i][j]|=1<<lookup[(a<<8)+b]
    for s in M:
        for t in M:
            assert s&t
            product_mask=reduce(int.__or__,(table[i][j] for i in members(s) for j in members(t)),0)
            assert any(x&product_mask==x for x in M)
    return sum(any(m&s==s for s in M) for n,m in masks.items() if record[n]['k']==4)


def main():
    banks=read('library_words.json.gz');e=D['poles'];assert set(e)==set(banks)
    sets={n:supports(r,e[n]) for n,r in banks.items()};masks={n:bits(s) for n,s in sets.items()}
    for n,r in banks.items():
        if not r['exact']:continue
        k=r['k']
        if len(inc(e[n]))<=18:assert exact_search(e[n],k)==sets[n]
        else:
            for j,w in enumerate(words(k)[0]):
                if j not in sets[n]:assert not feasible(e[n],w)
    counts=read('library_scan.json')['counts']
    for k in (4,5,6):
        reps,lookup=words(k);names=[n for n,r in banks.items() if r['k']==k];hits=0;opens=0
        for p in permutations(range(k)):
            perm=[lookup[pack(w[j] for j in p)] for w in reps]
            for i,b in enumerate(names):
                allowed=bits(perm[v] for v in sets[b])
                for a in names[:i+1]:
                    if masks[a]&allowed:hits+=1
                    else:
                        assert not (banks[a]['exact'] and banks[b]['exact'])
                        opens+=1
        assert counts[str(k)]==dict(hit=hits,open=opens,poles=len(names),exact_poles=sum(banks[n]['exact'] for n in names))
    size=closure(banks,masks);assert size==75
    joins=read('direct_joins.json')
    topology={r['index']:r for r in read('join_topology.json')}
    assert set(topology)=={i for i,r in enumerate(joins) if r['fine'] is None}
    for i,r in enumerate(joins):
        es=join_graph(e[r['a']],e[r['b']],r['pi'])
        if i in topology:
            cyclic_four(es);assert topology[i]==dict(index=i,n=len(inc(es)),simple=True,low=None)
        assert isinstance(r.get('bf'),str) or isinstance(r['fine'],str)
        for field in ('fine','bf'):
            if isinstance(r.get(field),str):bf(es,[letters[int(c,16)] for c in r[field]],field=='fine')
    print('281 poles and all 27 declared exact spectra verified; serial generators',size,
          'targeted joins',len(joins),'with P+',sum(isinstance(r['fine'],str) for r in joins))


if __name__=='__main__':main()
