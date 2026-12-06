"""Check statements using the joint data, including raw repairs in all six frames."""
from pathlib import Path
import sys,json
from itertools import combinations
from collections import Counter
from functools import reduce
from operator import xor
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'certificates'))
from check import D,LAB,EXTRA,FRAMES,PERMS,T,read,inc,stars,grp,census
from check_interfaces import supports,words,letters,idx,pack
def run():
    graphs=D['keys'];es=graphs['P+20']['edges'];cs=graphs['P+20']['colors'];s0=stars(es,cs)
    cv=read('templates.json');seen=set()
    for f in PERMS:
        ds=frozenset(s for s in set(s0.values())|EXTRA if frozenset(f[x] for x in s) in EXTRA)
        frame=frozenset(s for s in set().union(*FRAMES) if frozenset(f[x] for x in s) in EXTRA)
        if frame in seen:continue
        seen.add(frame);D0=[v for v,t in s0.items() if t in ds]
        for layers in cv['5']:
            masks=[sum(1<<j for j,l in enumerate(layers) if l>>i&1) for i in range(15)]
            syndrome=reduce(xor,masks);m=[masks[LAB.index(f[d])] for d in cs]
            h=sum(1<<e for e,x in enumerate(m) if (x^syndrome).bit_count()==2)
            g=grp(es,h);assert any(z%2 for z in Counter(g[v] for v in D0).values())
    assert len(seen)==6
    bank=read('library_words.json.gz');k=4;ws=D['poles']['W8'];reps,lookup=words(4)
    from itertools import product
    allowed=supports(bank['W8'],ws);assert len(allowed)==18
    wc=[p for p in product(letters,repeat=4) if lookup.get(pack(idx[d] for d in p)) in allowed]
    assert len(wc)==345 and sum(p[0]==p[3] and p[1]==p[2] for p in wc)==225
    assert sum(len(set(p))==4 for p in wc)==120
    examples=read('small_all_axes.json');assert len(examples['base']['edges'])==222
    assert len(cv['6'])==2 and all(all(x.bit_count()==5 for x in row) for row in cv['6'])
    for g in ('P+40','snark58'):
        z=graphs[g];assert all(len(x['vertices'])==4 for x in z['odd_shores'].values())
    print('All 50 raw repairs in six frames, the complete wire relation and the tree shores verified.')
if __name__=='__main__':run()
