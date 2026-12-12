"""Rigorous certificate for the two jumps. Run with python-flint, no optimizers.

s = sqrt(r), D = 1. The subdivisions have exact rational endpoints.
Arb encloses the full range of each expression including rounding errors.
"""
from fractions import Fraction as Q
import json
from pathlib import Path
from flint import arb, ctx

ctx.prec = 160
A = [arb(2)/5, arb(12)/5, arb(11)]
P = [arb(i)/400 for i in (1,26,373)]
CASES = [
    ("0.00514402379", "0.00514402380", ("0.99883","0.99885"), ("4.45687","4.45689")),
    ("0.15082477323", "0.15082477324", ("0.20200","0.20201"), ("0.83685","0.83687")),
]

def require(prop, what):
    if not prop:
        raise ArithmeticError(what)

def R(x):
    v = Q(x)
    return arb(v.numerator) / v.denominator

def box(pair):
    return R(pair[0]).union(R(pair[1]))

def values(s, c):
    w = [p*(-a*s).exp() for a,p in zip(A,P)]
    f = sum(w)
    d = sum(a*v for a,v in zip(A,w))
    # When wide intervals obscure positivity of f, simply subdivide.
    if not (s > 0 and f > 0):
        return None
    b = 1/f - 1
    t = (1/s**2+c)*b
    n = s*(1+c*s**2)*d - 2*f*(1-f)
    return t, n, n/(s**3*f**2), b, [v/f for v in w]

def mid(pair):
    return (Q(pair[0])+Q(pair[1]))/2

def exclude(domain, c, trial):
    """No global minimizer outside the allowed boxes in the supplied domain."""
    stack = [(*map(Q,domain),0)]
    count = 0
    while stack:
        a,b,level = stack.pop()
        s = box((a,b))
        data = values(s,c)
        if data is not None and (data[0]>trial or data[1]>0 or data[1]<0):
            count += 1
            continue
        require(level<65, f'inconclusive near {a}, {b}')
        m = (a+b)/2
        stack.extend(((a,m,level+1),(m,b,level+1)))
    return count

def lose(interval, c, trial_point):
    """Prove T on a whole branch box is larger than a feasible competitor."""
    trial = values(R(trial_point), c)[0]
    a,b = map(Q,interval)
    stack=[(a,b,0)]
    count=0
    while stack:
        a,b,level=stack.pop()
        m=(a+b)/2
        s=box((a,b))
        # Mean-value form reduces cancellation around a stationary point.
        lower_test=values(R(m),c)[0]+(s-R(m))*values(s,c)[2]
        if lower_test>trial:
            count+=1
            continue
        require(level<55, 'endpoint comparison inconclusive')
        stack.extend(((a,m,level+1),(m,b,level+1)))
    return count

def certify(case):
    left,right,slow,fast=case
    c=box((left,right))
    trial=values(R(mid(slow)),c)[0]
    # T >= a_min/s on the left. On the right (exp(a_min*s)-1)/s^2
    # increases for a_min*s >= 2. The two cutoffs are exact.
    require(A[0]*1000 > trial, 'left tail')
    require(A[0]*64>2 and ((A[0]*64).exp()-1)/64**2 > trial, 'right tail')
    pieces=[('0.001',slow[0]),(slow[1],fast[0]),(fast[1],64)]
    counts=[exclude(pair,c,trial) for pair in pieces]
    # A stationary point in each losing box is harmless. Its value must lose.
    losses=[lose(slow,R(left),mid(fast)),lose(fast,R(right),mid(slow))]
    observables=[]
    for region in [fast,slow]:
        s=box(region)
        t,_,_,b,prob=values(s,c)
        observables.append(dict(s=region,r=str(s**2),resets=str(b),
                                last_site=[str(v) for v in prob]))
    return dict(cost=[left,right],outside_leaves=counts,comparison_leaves=losses,
                branches_fast_then_slow=observables)

if __name__=='__main__':
    data=[certify(case) for case in CASES]
    result=json.dumps(data,indent=2)
    print(result)
    (Path(__file__).resolve().parents[1]/'data'/'certificate.json').write_text(result+'\n')
