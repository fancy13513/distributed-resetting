"""Produce the vector figures. Sampling here is only for illustration."""
from pathlib import Path
import json, csv
import numpy as np
import mpmath as mp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
from scipy.optimize import brentq
from inverse import objective,ROOT

plt.rcParams.update({'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#97a5b1',
    'axes.linewidth':.7,'axes.labelcolor':'#18364d','text.color':'#18364d','font.size':9,
    'xtick.color':'#43596b','ytick.color':'#43596b','xtick.major.width':.7,'ytick.major.width':.7,
    'svg.hashsalt':'reset','axes.titleweight':'bold','axes.titlesize':10,'legend.frameon':False,
    'axes.titlelocation':'left','axes.titlepad':10,'lines.linewidth':1.9})
navy='#184364'; red='#bc4f2c';teal='#007f76';colors=[red,teal,navy]
a=np.array([.4,2.4,11.])
p=np.array([1.,26.,373.])/400
def calc(s,c):
    e=p*np.exp(-np.asarray(s)[...,None]*a)
    f=e.sum(axis=-1)
    b=1/f-1
    return (c+1/s**2)*b, s*(1+c*s**2)*(e@a)-2*f*(1-f), e/f[...,None]
def wells(c):
    s=np.geomspace(.11,6,600)
    v=calc(s,c)[1]
    roots=[brentq(lambda x:calc(x,c)[1],s[i],s[i+1])
           for i in np.flatnonzero((v[:-1]<0)&(v[1:]>0))]
    return np.array(roots)

def frame():
    fig,axs=plt.subplots(1,2,figsize=(7.1,2.62),layout='constrained')
    for ax in axs:
        ax.grid(axis='y',color='#d7e1e5',lw=.6,zorder=-2)
        ax.set_axisbelow(True)
    return fig,axs
def finish(fig,name):
    fig.savefig(ROOT/'figures'/(name+'.svg'),metadata={'Date':None})
    plt.close(fig)
def switches():
    def gap(c):
        z=wells(c)
        return np.diff(calc(z[-2:],c)[0])[0]
    c1=brentq(gap,.005,.006,xtol=1e-15)
    c2=brentq(gap,.15,.16,xtol=1e-15)
    fig,(left,right)=frame()
    left.set(xscale='log',yscale='log',xlabel='Mean wait  $c$',ylabel='Optimal rate  $r^*$',
             title='A    Two switches',ylim=(.025,40),xlim=(.0007,.65))
    left.set_yticks([.04,.2,1,5,25],['0.04','0.2','1','5','25'])
    for i,(lo,hi) in enumerate(zip([.0007,c1,c2],[c1,c2,.65])):
        cc=np.geomspace(lo,hi,160)
        def opt(t):
            w=wells(t)
            return w[-1 if i==0 else (1 if i==1 else 0)]
        ss=np.array([opt(t) for t in cc])
        left.plot(cc,ss**2,color=colors[i])
        left.scatter(cc[[0,-1]],ss[[0,-1]]**2,s=18,c=colors[i],zorder=3)
    props=[]
    for i,c in enumerate([c1,c2]):
        z=wells(c)[-2:][::-1]
        v,_,w=calc(z,c)
        props.extend(list(w))
        left.plot([c,c],z**2,color='#8494a0',ls='--',lw=1,zorder=0)
        left.text(c*.79,(z[0]*z[1]),f'$c_{i+1}$',ha='right')
    right.set(title='B    Final launch before absorption',ylabel='Probability',ylim=(0,1.08))
    x=np.array([0.,.85,2.2,3.05]);bottom=np.zeros(4)
    for j,y in enumerate(np.array(props).T):
        right.bar(x,y,bottom=bottom,width=.68,color=colors[j],label=f'{a[j]:g}',edgecolor='white',lw=.4)
        for x0,y0,b0 in zip(x,y,bottom):
            if y0>.55:right.text(x0,b0+y0/2,f'{100*y0:.1f}%',va='center',ha='center',color='white',fontsize=8)
        bottom+=y
    right.set_xticks(x,['Fast','Slow','Fast','Slow'])
    right.set_xlabel('Switch 1             Switch 2')
    right.legend(ncol=3,loc='upper center',bbox_to_anchor=(.54,1.08),handlelength=1.1,
                 columnspacing=1,fontsize=8,frameon=True,framealpha=1,edgecolor='none',borderpad=.24)
    finish(fig,'switches')
    fig,(left,right)=frame()
    for ax,c,t,lim in [(left,c1,'A    First switch',(.09,50)),(right,c2,'B    Second switch',(.018,2.0))]:
        r=np.geomspace(*lim,1300);s=np.sqrt(r)
        y=calc(s,c)[0]
        w=wells(c)[-2:]
        ax.axhline(calc(w[0],c)[0],ls='--',lw=1,c='#8799a7')
        ax.plot(r,y,color=navy)
        ax.scatter(w**2,calc(w,c)[0],color=red,zorder=5,s=25)
        ax.set(xscale='log',xlim=lim,xlabel='Reset rate  $r$',ylabel='Mean time  $T_c$',title=t,
               ylim=(127,162) if c==c1 else (144,166))
    finish(fig,'wells')

def inverse():
    mp.mp.dps=75
    data=json.loads((ROOT/'data'/'designs.json').read_text())
    fig,(left,right)=frame()
    d=data['triple_wait']
    r=np.geomspace(.013,80,1300)
    f=np.exp(-np.outer(np.sqrt(r),np.array(d['a'],float)))@np.array(d['p'],float)
    t=float(d['time'])
    left.axhline(t,ls='--',lw=1,c='#8799a7')
    left.plot(r,(1/f-1)*(.001+1/r),c=teal)
    left.scatter([.04,1,25],[t]*3,s=25,color=red,zorder=5)
    left.set(xscale='log',xlim=(.013,80),ylim=(138,176),xlabel='Reset rate  $r$',ylabel='Mean time  $T_c$',
             title='A    Three prescribed optima')
    d=data['flat_wait']
    z=list(map(mp.mpf,d['a']+d['p']+[d['lam']]))
    C=mp.mpf(d['c'])
    b1=mp.diff(lambda s:objective(s,C,z)/(C+1/s**2),1)
    h=mp.mpf(d['leading'][0])
    with (ROOT/'data'/'response.csv').open('w',newline='') as out:
        w=csv.writer(out);w.writerow(['delta_c','delta_s','leading_delta_s'])
        for sign,color,lab in [(1,teal,'Longer wait'),(-1,red,'Shorter wait')]:
            xs=[];ys=[];asym=[]
            for k in range(-21,-3):
                dc=sign*mp.mpf(10)**k
                pred=-sign*abs(b1*dc/(6*h))**mp.mpf('.2')
                fun=lambda s:mp.diff(lambda t:objective(t,C+dc,z),s)
                s=mp.findroot(fun,(1+pred,1+pred*mp.mpf('1.01')),tol=mp.mpf('1e-58'))
                xs.append(float(abs(dc)));ys.append(float(abs(s-1)));asym.append(float(abs(pred)))
                w.writerow([mp.nstr(v,22) for v in [dc,s-1,pred]])
            right.scatter(xs,ys,s=15,marker='o' if sign==1 else 's',facecolor='none' if sign==1 else color,
                          edgecolor=color,label=lab,linewidth=.9,zorder=4 if sign==1 else 3)
    right.plot(xs,asym,lw=1.1,color=navy,ls='--',label='Power 1/5')
    right.set(xscale='log',yscale='log',xlabel=r'Wait offset  $|c-c_0|$',ylabel=r'Rate coordinate  $|s^*-1|$',
              title='B    Sixth-order minimum')
    right.set_xticks([10.**k for k in (-20,-15,-10,-5)])
    right.legend(loc='upper left',fontsize=8)
    finish(fig,'inverse')
if __name__=='__main__':
    switches()
    inverse()
