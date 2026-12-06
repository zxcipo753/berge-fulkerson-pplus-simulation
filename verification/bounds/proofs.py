"""Produce small-order refutations, or verify their reverse unit propagation using plain Python."""

from core import *

import all_stars

import small

class Propagation:
    def __init__(self,clauses):
        from collections import defaultdict
        self.watches=defaultdict(list);self.clauses=[];self.units=[];self.top=0;self.empty=False
        for c in clauses:self.add(c)

    def add(self,clause):
        c=list(dict.fromkeys(clause))
        self.top=max([self.top]+[abs(t) for t in c])
        if not c:self.empty=True;return
        if len(c)==1:self.units.append(c[0]);return
        idx=len(self.clauses);self.clauses.append(c)
        self.watches[c[0]].append(idx);self.watches[c[1]].append(idx)

    def conflicts(self,assumptions):
        if self.empty:return True
        values=bytearray(self.top+1);trail=[]
        def push(lit):
            i=abs(lit);v=1 if lit>0 else 2
            if values[i]:return values[i]==v
            values[i]=v;trail.append(lit);return True
        def false(lit):return values[abs(lit)]==(2 if lit>0 else 1)
        if any(not push(x) for x in (*self.units,*assumptions)):return True
        for lit in trail:
            watched=self.watches[-lit];i=0
            while i<len(watched):
                idx=watched[i];c=self.clauses[idx]
                if c[0]==-lit:c[0],c[1]=c[1],c[0]
                assert c[1]==-lit
                if false(-c[0]):i+=1;continue
                alt=next((j for j in range(2,len(c)) if not false(c[j])),None)
                if alt is None:
                    if not push(c[0]):return True
                    i+=1
                else:
                    c[1],c[alt]=c[alt],c[1]
                    watched[i]=watched[-1];watched.pop();self.watches[c[1]].append(idx)
        return False

def verify(clauses,proof):
    prop=Propagation(clauses)
    assert proof and proof[-1]==[]
    for c in proof:
        assert prop.conflicts([-x for x in c]), 'Invalid RUP clause'
        prop.add(c)

def problems():
    for mode,bound,simple in [('P+simple',20,True),('P+multi',18,False)]:
        for n in range(10,bound,2):
            for c in small.distributions(n):
                yield (mode,n,c),small.formula(c,simple)[0]
    for n in (10,12,14):
        for c in all_stars.all_counts(n):
            if all(all_stars.options(c)):
                yield ('BFsimple',n,c),all_stars.formula(c)[0]

def main():
    data=json.loads((HERE/'lower_bounds_rup.json').read_bytes())
    seen=set()
    for (mode,n,c),clauses in problems():
        key=mode+';'+str(n)+';'+','.join(map(str,c));seen.add(key)
        verify(clauses,data[key])
    assert set(data)==seen and len(seen)==66 and sum(map(len,data.values()))==6827
    print('Verified 66 refutations, 6827 RUP additions.')
