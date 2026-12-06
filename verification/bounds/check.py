"""Verification of finite boundaries and minimum orders. Use Python 3.10+ without -O."""
from collections import deque
from itertools import permutations
from core import *
from boundary import poles,pending,orbit,reps
from obstructions import topology
from snark import tait,sever
from repair import first_repair
from verify import P, partition_templates
import proofs,pure_transfer


def valid_word(block, word, lines=LINES):
    adj=[set() for _ in block]
    for ids in incidence(block).values():
        for i in ids:adj[i].update(j for j in ids if i!=j)
    allowed=[sum(1<<j for j,y in enumerate(LABEL) if x!=y and any({x,y}<=s for s in lines)) for x in LABEL]
    domains=[(1<<15)-1]*len(block)
    for j,d in enumerate(word,len(block)-len(word)):domains[j]=1<<LABEL.index(d)
    def solve(dom,queue):
        while queue:
            i=queue.pop()
            mask=dom[i];support=0
            while mask:
                bit=mask&-mask;mask^=bit;support|=allowed[bit.bit_length()-1]
            for j in adj[i]:
                m=support&dom[j]
                if not m:return False
                if m!=dom[j]:dom[j]=m;queue.append(j)
        j=min((i for i,x in enumerate(dom) if x.bit_count()>1),key=lambda i:dom[i].bit_count(),default=None)
        if j is None:return True
        mask=dom[j]
        while mask:
            b=mask&-mask;mask^=b;child=dom[:];child[j]=b
            if solve(child,[j]):return True
        return False
    return solve(domains,list(range(len(block))))


def words(block,models,k):
    result=set()
    for row in models:
        check_coloring(block,row);result.update(orbit(tuple(row[-k:])))
    return result


def boundary_check():
    ps=poles()
    assert ps['Q35a']==ps['Q35b']
    for k,sec in json.loads((HERE/'boundary_witnesses.json').read_text()).items():
        k=int(k);sets={}
        for n,r in sec['poles'].items():
            assert list(map(tuple,r['edges']))==list(map(tuple,ps[n]))
            sets[n]=words(ps[n],r['witnesses'],k)
        for pair,missing in sec['pending'].items():
            a,b=pair.split('|');assert not missing and not pending(sets[a],sets[b],k)
    ext=json.loads((HERE/'extension_witnesses.json').read_text())
    w=ps['W8'];b=ps['B50']
    full=words(w,ext['4']['witnesses']['W8'],4);basis=words(b,ext['4']['witnesses']['B50'],4)
    assert len(full)==345 and all((row in full)==valid_word(w,row) for row in reps(4))
    pis=[p for p in permutations(range(4)) if all(tuple(row[i] for i in p) in basis for row in full)]
    assert len(pis)==8 and (0,3,1,2) in pis
    internals=[e for e in b if len(e)==2]
    ports=[e[0] for e in b[-4:]]
    assert len(set(ports))==4 and all(not set(e)<=set(ports) for e in internals)
    for skip in range(len(internals)):
        adjacency={}
        for i,(u,v) in enumerate(internals):
            if i==skip:continue
            adjacency.setdefault(u,[]).append(v);adjacency.setdefault(v,[]).append(u)
        visited={ports[0]};queue=[ports[0]]
        for u in queue:
            for v in adjacency.get(u,[]):
                if v not in visited:visited.add(v);queue.append(v)
        assert len(visited)==50
    # Four exterior endpoints must be distinct for the cyclic connectivity argument.
    seed=dataset()['PCCE52-b']['edges']
    image=json.loads((HERE.parent/'witnesses.json').read_text())['identifications']['ring-base']['vertex_image']
    for es,original in [(seed,list(range(8,16))),(b,image[8:16])]:
        vertex=set(original);inner={tuple(sorted((original.index(u),original.index(v)))) for u,v in
                                        (e for e in es if len(e)==2 and set(e)<=vertex)}
        assert inner=={tuple(sorted(e)) for e in w if len(e)==2}
        cut=[e for e in es if len(e)==2 and len(set(e)&vertex)==1]
        assert len(cut)==len({v for e in cut for v in e if v not in vertex})==4
        assert all(e[0] not in vertex for e in es if len(e)==1)
    pure_transfer.validate(valid_word)
    c5=words(ps['C5'],ext['5']['witnesses']['C5'],5)
    near=json.loads((HERE/'nearest_witnesses.json').read_text())
    from nearest import bf_reps
    full_reps=bf_reps()
    for r in near['poles'].values():
        states=words(r['edges'],r['witnesses'],5)
        assert not r['remaining'] and not pending(c5,states,5)
        assert int(r['full_BF_mask'])==sum(1<<i for i,w in enumerate(full_reps) if valid_word(r['edges'],w,ALL_LINES))
    print('All labelled joins and 345-word extension verified.')


def petersen_parity(edges):
    inc=incidence(edges);matchings=[]
    def visit(remaining,used):
        if not remaining:matchings.append(used);return
        v=min(remaining)
        for e in inc[v]:
            w=sum(edges[e])-v
            if w in remaining:visit(remaining-{v,w},used|{e})
    visit(set(inc),set())
    assert len(matchings)==6
    assert all(len(a&b)==1 for a,b in combinations(matchings,2))
    assert all(sum(i in m for m in matchings)==2 for i in range(len(edges)))


def nine_check():
    data=dataset();spec=json.loads((HERE/'nine_covers.json').read_text())
    assert spec.keys()==data.keys()
    for name,r in spec.items():
        es=data[name]['edges']
        if r['status']=='SAT':ms=r['masks']
        elif r['status']=='periodic lift of R1':
            k=int(name[1:]);base=spec['R1']['masks'];ms=base[:-4]*k+base[-4:]*k
        else:
            assert name in ('Petersen','K4[P-v]','Prism[P-v]','K33[P-v]','Cube[P-v]')
            if name=='Petersen':petersen_parity(es)
            else:
                inside=set(range(9))
                cap=[tuple(v if v in inside else 9 for v in e) for e in es if set(e)&inside]
                assert sum(9 in e for e in cap)==3
                petersen_parity(cap)
            continue
        assert len(es)==len(ms) and all(0<m<512 and m.bit_count()==3 for m in ms)
        assert all(ms[a]|ms[b]|ms[c]==511 for a,b,c in incidence(es).values())
    print('Nine-matching positives verified',sum(x['status'] in ('SAT','periodic lift of R1') for x in spec.values()))


def cut_target():
    for p in PARTS:
        tree=[e for e,d in zip(P,LABEL) if (p&d).bit_count()==1]
        seen={0}
        for _ in range(10):
            seen.update(v for e in tree if seen.intersection(e) for v in e)
        assert len(tree)==9 and len(seen)==10
    for mode,first,limit in [('BF',set(LABEL),4),('P+',EXTRA,5)]:
        neighbors={d:{a for s in STARS if d in s for a in s-{d}} for d in LABEL}
        tests={d:sum(1<<i for i,p in enumerate(PARTS) if (d&p).bit_count()==1) for d in LABEL}
        layer={(d,tests[d]) for d in first}
        for length in range(1,limit+2):
            blocked=any(d in first and mask==0 for d,mask in layer)
            assert blocked==(length==limit+1)
            layer={(f,mask&tests[f]) for d,mask in layer for f in neighbors[d]}


def check_examples():
    examples=json.loads((HERE/'key_examples.json').read_text())
    for name,g in examples.items():
        e,c=g['edges'],g['colors']
        simple=len({tuple(sorted(t)) for t in e})==len(e)
        assert g['n']==len(incidence(e))==len(e)*2//3
        assert simple==(name!='P+18-multi')
        d=check_coloring(e,c,ALL_LINES if name=='BF16' else LINES)
        assert d==g['defects'] and not good_parts(e,c,d)
        assert odd_shores(e,c,d)==g['odd_shores']
        assert list(topology(e,True))==g['topology']
        if 'tait' in g:
            assert len(g['tait'])==len(e)
            assert all({g['tait'][i] for i in v}=={1,2,4} for v in incidence(e).values())
            normal=sorted(next(iter(STARS)))
            assert len(good_parts(e,[normal[x.bit_length()-1] for x in g['tait']],[]))==10
        if 'five' in g:check_even_cover(e,g['five'])
        ans=first_repair(e,c)
        assert (None if ans is None else list(ans[:2]))==g['translated_test']
    sn=json.loads((HERE/'snark.json').read_text());source=dataset()[sn['source']]['edges']
    assert not tait(sever(source,*sn['cut']))[0]
    assert len(examples['snark58']['edges'])==len(sn['edges'])
    # Verify the uncolourable opened donor really occurs as a shore.
    off=40;inner=[tuple(sorted((u-off,v-off))) for u,v in sn['edges'] if min(u,v)>=off]
    assert sorted(inner)==sorted(tuple(sorted(e)) for j,e in enumerate(source) if j not in sn['cut'])
    assert examples['snark58']['edges']==sn['edges']
    print('Exact obstructions, shores, colourability and constructions verified.')


if __name__=='__main__':
    assert __debug__
    cut_target();proofs.main();check_examples();nine_check();boundary_check()
