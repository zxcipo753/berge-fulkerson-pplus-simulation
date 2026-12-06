"""Five-layer repair by independent translations on the noncrossing cycles."""
from functools import lru_cache
from itertools import permutations
from core import *
from verify import partition_templates


@lru_cache(maxsize=1)
def tables():
    table=json.loads((HERE.parent/'witnesses.json').read_text())['five_cover_on_P']
    return {p:dict(zip(LABEL,t)) for p,t in partition_templates(table).items()}


def solve_bits(equations, num_vars):
    basis={}
    for left,right in equations:
        while left:
            i=left.bit_length()-1
            if i not in basis:
                basis[i]=left,right
                break
            l,r=basis[i]
            left^=l;right^=r
        if not left and right:
            return None
    solution=0
    for i,(left,right) in sorted(basis.items()):
        if (solution&left).bit_count()%2!=right:
            solution |= 1<<i
    assert solution.bit_length()<=num_vars
    return solution


def extended(edges, colors, part):
    n=len(edges)*2//3
    lut=tables()[part]
    masks=[lut[d] for d in colors]
    syndrome=0
    for d in EXTRA:syndrome^=lut[d]
    points=[1<<i for i in range(5) if syndrome>>i&1]
    outside=31^syndrome
    assert len(points)==4
    inc=incidence(edges)
    groups=components(n,edges,colors,part)
    cross=[(part&d).bit_count()==1 for d in colors]
    noncross=[[e for e in inc[v] if not cross[e]] for v in range(n)]
    cycle_of={}
    cycles=[]
    for e,is_cross in enumerate(cross):
        if is_cross or e in cycle_of:continue
        j=len(cycles); cycle=[e];cycle_of[e]=j
        for i in cycle:
            for v in edges[i]:
                assert len(noncross[v])==2
                for f in noncross[v]:
                    if f not in cycle_of:cycle.append(f);cycle_of[f]=j
        cycles.append(cycle)
    coeff={g:0 for g in groups};rhs={g:0 for g in groups}
    for v in range(n):
        h=groups[v]
        a,b,c=(masks[i] for i in inc[v])
        r=a^b^c
        assert r in (0,syndrome)
        rhs[h]^=int(bool(r))
        if noncross[v]:
            e,f=noncross[v]; j=cycle_of[e]
            x,y=(points.index(masks[i]^outside) for i in (e,f))
            z=x^y
            assert z and j==cycle_of[f]
            # A pair {x,y} is stabilized by translations 0 and z.
            for i,t in enumerate((1,2)):
                if t!=z:coeff[h]^=1<<(2*j+i)
    solution=solve_bits(((coeff[g],rhs[g]) for g in coeff),2*len(cycles))
    if solution is None:return None
    for j,cycle in enumerate(cycles):
        shift=(solution>>(2*j))&3
        for i in cycle:
            x=points.index(masks[i]^outside)
            masks[i]=outside|points[x^shift]
    odd=set()
    for v in range(n):
        a,b,c=(masks[i] for i in inc[v]);r=a^b^c
        assert r in (0,syndrome)
        if r:odd.add(v)
    seen=set()
    for root in range(n):
        if root in seen:continue
        order=[root];seen.add(root);parent={}
        for u in order:
            for e in inc[u]:
                v=sum(edges[e])-u
                if cross[e] and v not in seen:
                    seen.add(v);order.append(v);parent[v]=u,e
        for v in reversed(order[1:]):
            if v in odd:
                u,e=parent[v];masks[e]^=syndrome
                odd.symmetric_difference_update((u,v))
        assert root not in odd
    check_even_cover(edges,masks)
    return masks


def repair_all(edges,colors):
    return {str(p):m for p in PARTS if (m:=extended(edges,colors,p)) is not None}


@lru_cache(maxsize=1)
def frames():
    seen=set();rows=[]
    for pi in permutations(range(6)):
        lut={d:sum(1<<pi[i] for i in range(6) if d>>i&1) for d in LABEL}
        spread=frozenset(s for s in ALL_LINES if frozenset(lut[d] for d in s) not in STARS)
        if spread not in seen:seen.add(spread);rows.append(lut)
    assert len(rows)==6
    return rows


def first_repair(edges,colors):
    for i,f in enumerate(frames()):
        row=[f[d] for d in colors]
        for part in PARTS:
            masks=extended(edges,row,part)
            if masks is not None:return i,part,masks
    return None


if __name__=='__main__':
    rows=json.loads((HERE/'obstructions.json').read_text())
    for k,r in rows.items():
        ok=repair_all(r['edges'],r['colors'])
        print(k,list(ok))
