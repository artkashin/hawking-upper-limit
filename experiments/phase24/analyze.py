"""Finite-domain checks and an explicitly provisional 1/r energy extraction."""
import json
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq
import matplotlib.pyplot as plt
from .batch import BASE, INPUT, OUT, cases
from .shell import tune
from .rays import classify
from .modes import rate, threshold, shoot


def read(name):
    return np.genfromtxt(OUT/(name+'.csv.gz'),names=True,delimiter=',').view(np.recarray)


def hawking(a,b,f,**kw):
    return 4*np.pi*(2*f*f+(a+b)**2/(32*np.pi**2*b))


def constraint(x,axis='w'):
    # Independent null variation before fixing conformal gauge.
    pi=np.pi
    b,a,c,f,d=(BASE[k] for k in ('b','a','c','f','D'))
    r=x.r
    g=r*r*np.exp(-2*x.h)
    R,P,Z=-4*g*np.array([x.ruw,x.phiuw,x.chiuw])
    S=R/r+4*g*x.ru*x.rw/r**2
    eta=2+8*g*x.huw+2*S
    A=1-eta/6
    D=d+a*x.phi+8*pi*f*x.chi
    K=(c-2*b/3)/(12*pi)*(eta-6*R/r)
    # This routine uses a rectangular block (rows u, columns w).
    def du(y):
        return CubicSpline(x.u[:,0],y)(x.u[:,0],1)
    def dw(y):
        return CubicSpline(x.w[0],y,axis=1)(x.w[0],1)
    der=du if axis=='u' else dw
    pu,pw,zu,zw=du(x.phi),dw(x.phi),du(x.chi),dw(x.chi)
    Y=(r*r+2*K+4*D*eta/3+8*b*x.phi-4*b*P/3
       -32*pi*g*(b*pu*pw+zu*zw)/3+16*b*g*(pu*x.rw+pw*x.ru)/(3*r))
    v=x.ru if axis=='u' else x.rw
    t,l=der(x.phi),der(x.chi)
    terms=np.array([-der(der(Y)),2*(der(x.h)-v/r)*der(Y),6*v*v,
                    -16*pi*A*(b*t*t+l*l),16*b*A*t*v/r,
                    -der(-12*K/r)*v,-der(-16*pi*b*P-4*b*(eta-2)/3+8*b*S)*t,
                    -der(-16*pi*Z)*l,-der(8*b*P)*v/r])
    return abs(terms.sum(axis=0))/np.maximum(abs(terms).sum(axis=0),1e-30)


def crossing(y):
    idx=np.where((y.rw[:-1]>0)&(y.rw[1:]<=0))[0]
    if not len(idx):
        return None
    i=idx[0]
    spline=lambda key: CubicSpline(y.w,y[key])
    w=brentq(spline('rw'),y.w[i],y.w[i+1])
    return dict(w=w,bracket=[y.w[i],y.w[i+1]],count=int(len(idx)),
                **{k:float(spline(k)(w)) for k in ('r','ru','ruw','affine','h','thetaU')})


def ledger(ends,alpha=0):
    # Interpolate endpoints to common u. Fit each field in inverse areal radius.
    u=np.arange(0.,401.)
    def sample(y):
        return CubicSpline(y.u,np.array([1/y.r,np.exp(2*y.h)/(2*y.rw),
                                         -4*np.exp(-2*y.h)*y.ru*y.rw,y.phi,y.chi]).T)(u)
    data=np.stack([sample(y) for y in ends],axis=1)
    coef=np.linalg.solve(data[:,:,:1]**np.arange(len(ends)),data[:,:,1:])
    G,F,z1,z2=coef[:,0].T
    B=-coef[:,1,1]/2
    U=cumulative_trapezoid(G,u,initial=0)
    def der(t):
        return CubicSpline(U,t)(U,1)
    z=np.stack([z1,z2],axis=1)
    p=der(z)
    s=coef[:,1,2:]
    b=BASE['b']
    j=-8*b*p[:,0]/3
    Lmb=8*np.pi*np.array([b,1])
    C=alpha*((p*der(s))@Lmb)
    E=B-j/2-j*der(j)/4+(der(p)*s-5*p*der(s))@Lmb/3+C
    L=.75*der(j)**2+(p*p+2*der(p)*der(s))@Lmb-der(C)
    m=10-cumulative_trapezoid(L,U,initial=0)
    return np.stack([u,U,F-1+der(j),B,E,L,m,C],axis=1)


def main():
    report={}
    fig,ax=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    for name,M,step,end,change in cases():
        if end>100: continue
        x=read(name)
        par=BASE|change
        ray={10:408,12:478,14:550}[M]+(80 if name=='farther' else 0)
        y=x[x.u==ray]
        t=x[(x.u==ray-10)&(x.w==100)]
        z=x[x.u==0][-1]
        entry=dict(A100=z.rw,m100=z.mMS,AH=hawking(**par),D=par['D'],
                   critical=.87616*np.sqrt(-par['D']),ray=ray,
                   crossing=crossing(y) if len(y) else None,
                   probe_r=float(t.r[0]) if len(t) else None)
        if not change:
            block=x[(x.u>=ray-24)&(x.u<=ray-2)&(x.w>=10)].reshape(12,-1)
            for direction in 'uw':
                residual=constraint(block,direction)[4:-4,4:-4]
                entry['max_'+direction]=float(np.max(residual))
            if step==.5:
                ax[0,0].plot(y.w,y.thetaW,label=f'M={M}')
                ax[0,1].plot(y.w,y.thetaU)
        report[name]=entry
    for axis,label in zip(ax[0],['Outgoing expansion','Ingoing expansion']):
        axis.axhline(0,color='k',lw=.6)
        axis.set(xlabel='w',ylabel=label)
    ax[0,0].legend()
    for m in (10,12,14):
        values=[report[f'm{m}_{s}']['crossing']['w'] for s in (2,1,.5)]
        ax[1,0].loglog([2,1],abs(np.diff(values)),'o-',label=str(m))
    ax[1,0].set(xlabel='Coarser step',ylabel='Crossing shift under halving')
    ax[1,0].legend()
    report['modes']=dict(pc=[threshold(e,R) for e,R in [(1e-5,15),(1e-7,25),(1e-9,35)]],
                         growth08=rate(.8),above095=[shoot(.95,t) for t in (0,.025,.05,.1,.2)])
    report['shell']={str(m):tune(m) for m in (10,12,14)}
    for name,end,step in [('scaled1',1800,1),('scaled2',1800,2)]:
        raw=np.loadtxt(OUT/(name+'.csv.gz'),delimiter=',',skiprows=1)
        names='u w r h phi chi ru rw ruw huw affine mMS thetaU thetaW phiuw chiuw'.split()
        report[name]=classify(np.rec.fromarrays(raw.T,names=names),end,step)
    ends=[]
    for w in (500,1000,2000):
        raw=np.loadtxt(OUT/f'long{w}.csv.gz',delimiter=',',skiprows=1)
        x=np.rec.fromarrays(raw.T,names=names)
        y=x[x.w==w]
        ends.append(y[y.u<403])
        report['long'+str(w)]=dict(last_u=y.u[-1],last_r=y.r[-1],max_slope=max(abs(y.ru)))
    fine=[]
    for w in (500,1000,2000):
        x=read('refined'+str(w))
        fine.append(x[x.w==w])
    for n,subset in enumerate((ends[:2],ends[1:],ends,fine[:2],fine[1:],fine)):
        for alpha in (-1,0,1):
            t=ledger(subset,alpha)
            np.savetxt(OUT/f'cuts{n}_{alpha}.csv',t,delimiter=',',header='u,U,F_res,B,E,L,m,C')
            k=slice(5,-5)
            report[f'cuts{n}_{alpha}']=dict(max_mismatch=max(abs(t[k,4]-t[k,6])),
                max_F_error=max(abs(t[k,2])),L395=t[-6,5],U395=t[-6,1],m395=t[-6,6],E395=t[-6,4])
            if alpha==0 and n<3:
                ax[1,1].plot(t[k,1],t[k,5],label=['500/1000','1000/2000','all three'][n])
    ax[1,1].set(xlabel='Estimated Bondi time',ylabel='Finite-radius flux estimate',xlim=(350,575))
    ax[1,1].legend()
    fig.savefig(OUT/'diagnostics.png',dpi=150)
    (OUT/'checks.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
