"""Independent finite-domain check of pure Petersen compression through B."""
from itertools import permutations
from boundary import poles
from core import *
from check_boundaries import distance_reps


def validate(valid_word):
    ps=poles();b=ps['B50'];w=ps['W8'];reps=distance_reps();x=LABEL[0]
    orbits=set()
    for j in reps:
        orb=set()
        for perm in permutations(range(6)):
            f={d:sum(1<<perm[k] for k in range(6) if d>>k&1) for d in LABEL}
            if {frozenset(f[d] for d in s) for s in STARS}==STARS:orb.add((f[x],f[LABEL[j]]))
        assert not orbits&orb;orbits|=orb
    assert len(orbits)==225
    for j in reps[1:]:
        y=LABEL[j]
        for z in LABEL:
            t=x^y^z
            if t in LABEL:assert not valid_word(b,(x,y,z,t),STARS)
    for j in reps:
        y=LABEL[j];ok=valid_word(b,(x,x,y,y),STARS)
        assert ok==(j!=reps[-1])
        if ok:assert valid_word(w,(x,y,y,x),STARS)
    print('Pure compression verified by all port orbits.')


if __name__=='__main__':
    from check import valid_word
    validate(valid_word)
