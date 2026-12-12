"""A separate, event-driven simulation. No time grid, no use of the MFPT formula to sample."""
from pathlib import Path
import csv
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
DIST=np.array([.4,2.4,11.])
PROB=np.array([1,26,373])/400
def sample(s,c,n,seed):
    rng=np.random.default_rng(seed)
    active=np.arange(n)
    times=np.zeros(n)
    resets=np.zeros(n,dtype=int)
    last=np.zeros(n,dtype=int)
    while active.size:
        k=active.size
        j=np.searchsorted(np.cumsum(PROB),rng.random(k))
        normal=rng.standard_normal(k)
        with np.errstate(divide='ignore'):
            hit=DIST[j]**2/(2*normal**2)
        clock=rng.exponential(1/s**2,k)
        fail=clock<hit
        times[active]+=np.minimum(clock,hit)+c*fail
        last[active[~fail]]=j[~fail]
        active=active[fail]
        resets[active]+=1
    w=PROB*np.exp(-s*DIST)
    theory=(1/w.sum()-1)*(1/s**2+c)
    se=times.std(ddof=1)/np.sqrt(n)
    return [s,c,n,seed,theory,times.mean(),se,(times.mean()-theory)/se,resets.mean(),
            *list(np.bincount(last,minlength=3)/n)]
if __name__=='__main__':
    cases=[(4.45687975,.005144023798),(.99883926,.005144023798),
           (.83685878,.150824773238),(.20200504,.150824773238)]
    with (ROOT/'data'/'simulation.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow('s c n seed theory mean se z mean_resets last1 last2 last3'.split())
        for i,(s,c) in enumerate(cases):
            row=sample(s,c,20000,97931+i)
            writer.writerow(row)
            print(row)
