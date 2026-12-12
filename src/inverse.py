"""Hermite interpolation for inverse design. Examples use 80 decimal digits."""
import json
from pathlib import Path
import mpmath as mp

ROOT=Path(__file__).resolve().parents[1]

def system(spec,c,z):
    """spec lists (s_i, half_order_i), z=(a_1,...,a_m,p_1,...,p_m,lambda)."""
    m=sum(h for _,h in spec)
    a=z[:m]; p=z[m:2*m]; L=z[-1]
    out=[sum(p)-1]
    for s,h in spec:
        b=L+s*s
        # q_j = (-1)^j F^(j)(s)/j! for F=L/(L+s^2).
        q=[L/b]
        for j in range(1,2*h):
            q.append((2*s*q[-1]-(q[j-2] if j>1 else 0))/b)
        for j,v in enumerate(q):
            val=mp.fsum(w*mp.exp(-x*s)*x**j for w,x in zip(p,a))/mp.factorial(j)
            out.append(val-(1-c*L)*v-(c*L if j==0 else 0))
    return out

def solve(spec,c,z):
    spec=[(mp.mpf(s),h) for s,h in spec]
    c=mp.mpf(c)
    sol=list(mp.findroot(lambda *args:tuple(system(spec,c,args)),tuple(z),
                         tol=mp.mpf('1e-65'),maxsteps=60))
    m=sum(h for _,h in spec)
    if not (all(x>0 for x in sol) and c*sol[-1]<1 and all(
            sol[i]<sol[i+1] for i in range(m-1))):
        raise ValueError('nonphysical solution')
    err=max(map(abs,system(spec,c,sol)))
    if err>mp.mpf('1e-60'):
        raise ArithmeticError('insufficient precision')
    return sol

def objective(s,c,z):
    m=len(z)//2
    phi=mp.fsum(p*mp.exp(-a*s) for a,p in zip(z[:m],z[m:2*m]))
    return (c+1/s**2)*(1/phi-1)

def examples():
    mp.mp.dps=80
    # Starting guesses rounded to two or three significant figures.
    seed=['.9','3.16','7.27','.032','.216','.752','.023']
    flat=[('1',3)]
    f=solve(flat,0,list(map(mp.mpf,seed)))
    g=solve(flat,'.01',f)
    spec=[('.2',1),('1',1),('5',1)]
    t=solve(spec,0,list(map(mp.mpf,['.397','2.34','10.65','.00205','.0583','.94','.00706'])))
    d=solve(spec,'.001',t)
    for tag,S,c,z in [('flat',flat,'0',f),('flat_wait',flat,'.01',g),
                      ('triple',spec,'0',t),('triple_wait',spec,'.001',d)]:
        C=mp.mpf(c)
        # Independent check by differentiating the time instead of F.
        target=1/z[-1]-C
        errs=[];leading=[]
        for s,h in S:
            func=lambda x:objective(x,C,z)-target
            co=mp.taylor(func,mp.mpf(s),2*h)
            errs.extend(abs(v) for v in co[:-1])
            leading.append(co[-1])
        if min(leading)<=0 or max(errs)>mp.mpf('1e-50'):
            raise ArithmeticError('contact failed')
        yield tag,dict(spec=S,c=c,a=z[:3],p=z[3:6],lam=z[-1],
                       time=target,max_low_coefficient=max(errs),leading=leading)

if __name__=='__main__':
    J=json.dumps(dict(examples()),indent=2,default=lambda x:mp.nstr(x,72))
    (ROOT/'data'/'designs.json').write_text(J+'\n')
    print(J)
