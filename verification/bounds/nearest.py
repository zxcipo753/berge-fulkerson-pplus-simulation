"""Join a closest *real* five-pole for each formal profile to a pentagon."""

from boundary import *

def bf_reps():
    def signature(w):return tuple(sorted(sum(1<<j for j,d in enumerate(w) if d>>i&1) for i in range(6)))
    types={signature(w):w for w in reps(5)}
    assert len(types)==56
    return [types[t] for t in sorted(types)]
