"""RUP certificate for the pure Petersen obstruction used as a 3-sum factor."""
from pathlib import Path
from itertools import combinations
from collections import defaultdict
from functools import lru_cache
import gzip,json

ROOT=Path(__file__).resolve().parent


def formula(graph,petersen):
    def inc(g):
        out=defaultdict(list)
        for i,ends in enumerate(g):
            for v in ends:out[v].append(i)
        return out
    def var(e,d):return 15*e+d+1
    overlap=[[j for j,y in enumerate(petersen) if j!=i and set(x)&set(y)] for i,x in enumerate(petersen)]
    cnf=[]
    for e in range(len(graph)):
        row=[var(e,j) for j in range(15)];cnf.append(row)
        for a,b in combinations(row,2):cnf.append([-a,-b])
    adj=inc(graph)
    for e,f,h in adj.values():
        for a,b in ((e,f),(f,h),(h,e)):
            for d,choices in enumerate(overlap):cnf.append([-var(a,d)]+[var(b,j) for j in choices])
    for e,d in zip(adj[0],inc(petersen)[0]):cnf.append([var(e,d)])
    return cnf


def refutation(cnf,proof):
    # Two watched literals per clause. Deletions are unnecessary for RUP.
    clauses=[];watches=defaultdict(list);units=[]
    def add(c):
        c=list(dict.fromkeys(c))
        if len(c)>1:
            j=len(clauses);clauses.append(c)
            for lit in c[:2]:watches[lit].append(j)
        elif c:units.append(c[0])
    for c in cnf:add(c)
    def conflict(c):
        marked=set();pending=units+[-lit for lit in c]
        for lit in pending:
            if -lit in marked:return True
            if lit in marked:continue
            marked.add(lit);lst=watches[-lit];i=0
            while i<len(lst):
                j=lst[i];row=clauses[j]
                if row[1]==-lit:row[0],row[1]=row[1],row[0]
                assert row[0]==-lit
                if row[1] in marked:i+=1;continue
                replacement=next((h for h in range(2,len(row)) if -row[h] not in marked),None)
                if replacement is None:
                    if -row[1] in marked:return True
                    pending.append(row[1]);i+=1
                else:
                    row[0],row[replacement]=row[replacement],row[0]
                    lst[i]=lst[-1];lst.pop();watches[row[0]].append(j)
        return False
    assert proof and proof[-1]==[]
    for c in proof:
        assert conflict(c)
        add(c)


