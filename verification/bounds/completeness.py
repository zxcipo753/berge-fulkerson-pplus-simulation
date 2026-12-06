"""Check the star-count reduction and reproduce the residual translation exclusions."""
import gzip,json
from pathlib import Path
from all_stars import all_counts,options,fibers
from small import distributions
from core import *
from repair import first_repair
BASE=Path(__file__).resolve().parents[1]
def main():
    assert Counter(v.bit_count() for v in fibers()[0])=={0:1,6:10,8:15,10:6}
    for n,total,needed in [(10,64,0),(12,173,1),(14,450,7)]:
        counts=all_counts(n);assert len(counts)==total and sum(all(options(c)) for c in counts)==needed
    assert [len(list(distributions(n))) for n in (10,12,14,16,18)]==[0,1,3,10,30]
    data=json.loads(gzip.decompress((BASE/'certificates/inputs.json.gz').read_bytes()))
    samples=json.loads((BASE/'certificates/residual_colors.json').read_bytes())
    assert len(samples)==463
    for n,c in samples:assert first_repair(data['graphs'][n],c) is None
    print('Minimum-order reductions and six-frame translation exclusions for all 463 inputs verified.')
if __name__=='__main__':main()
