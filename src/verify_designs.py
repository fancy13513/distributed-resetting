"""Interval fixed-point check of the four displayed designs from designs.json."""
from pathlib import Path
import json
from flint import arb, arb_mat, ctx

ctx.prec=320
ROOT=Path(__file__).resolve().parents[1]

def equations(spec,c,z):
    m=len(z)//2
    a,p,L=z[:m],z[m:2*m],z[-1]
    H=[[sum(p)-1]]
    J=[[0]*m + [1]*m + [0]]
    for raw,h in spec:
        s=arb(raw)
        b=L+s*s
        q=[L/b]
        dq=[s*s/b**2]
        for i in range(1,2*h):
            q.append((2*s*q[-1]-(q[-2] if i>1 else 0))/b)
            dq.append((2*s*dq[-1]-(dq[-2] if i>1 else 0)-q[-1])/b)
        e=[(-s*x).exp() for x in a]
        for i,v in enumerate(q):
            if i:
                e=[w*x/i for w,x in zip(e,a)]
            h0=int(i==0)
            H.append([sum(w*y for w,y in zip(p,e))-(1-c*L)*v-c*L*h0])
            J.append([w*y*(i/x-s) for w,y,x in zip(p,e,a)] + e +
                     [c*(v-h0)-(1-c*L)*dq[i]])
    return arb_mat(H),arb_mat(J)

def check(data):
    spec,c=data['spec'],arb(data['c'])
    z=[arb(x).mid() for x in data['a']+data['p']+[data['lam']]]
    n=len(z); m=n//2
    radius=arb('1e-48')
    delta=arb(0,'1.00001e-48')
    region=[x+delta for x in z]
    H,J=equations(spec,c,z)
    Y=J.inv()
    R=arb_mat([[Y[i,j].mid() for j in range(n)] for i in range(n)])
    identity=arb_mat([[int(i==j) for j in range(n)] for i in range(n)])
    D=equations(spec,c,region)[1]
    M=identity-R*D
    b=R*H
    norm=max(sum(abs(M[i,j]).upper() for j in range(n)) for i in range(n))
    error=max(abs(b[i,0]).upper() for i in range(n))
    if not (norm<1 and error+norm*radius<radius):
        raise ArithmeticError('contraction condition failed')
    if not (all(v>0 for v in region) and all(region[i]<region[i+1] for i in range(m-1))
            and c*region[-1]<1):
        raise ArithmeticError('invalid physical parameters')
    if not (norm<arb('6e-43') and error<arb('2e-68')):
        raise ArithmeticError('reported quantitative bounds not reproduced')
    return dict(radius='1e-48',residual_bound=str(error),contraction_bound=str(norm))

if __name__=='__main__':
    data=json.loads((ROOT/'data'/'designs.json').read_text())
    result=json.dumps({k:check(v) for k,v in data.items()},indent=2)
    print(result)
    (ROOT/'data'/'design_checks.json').write_text(result+'\n')
