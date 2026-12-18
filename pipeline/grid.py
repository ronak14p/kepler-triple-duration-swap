"""Conditional forward calibration on pairs with feasible circular detections."""
import numpy as np
import pandas as pd
from scipy.stats import binom, binomtest
from pipeline.study import matrix, pairs, loss, swap, test

def rotate(c, sigma, rng):
    # Signed line-of-sight component after tilt about a random azimuth.
    tilt = rng.rayleigh(sigma, size=c.shape)
    return c*np.cos(tilt)+np.sqrt(1-c*c)*np.sin(tilt)*np.cos(rng.uniform(0,2*np.pi,c.shape))

def draw(limit, sigma, rng, size):
    # Start on the tightest orbit. Isotropy makes the reverse kernel identical.
    n = len(limit)
    anchor = limit.argmin(1)
    rows = np.arange(n*size)
    out = np.empty((len(rows),3))
    while len(rows):
        i = rows % n
        j = anchor[i]
        ca = rng.uniform(-1.,1.,len(i))*limit[i,j]
        parent = rotate(ca,sigma,rng)
        candidate = rotate(np.broadcast_to(parent[:,None],(len(i),3)),sigma,rng)
        candidate[np.arange(len(i)),j] = ca
        ok = (abs(candidate)<limit[i]).all(1)
        out[rows[ok]] = candidate[ok]
        rows = rows[~ok]
    return out.reshape(size,n,3)

def diagnostics(m):
    y,w = matrix(m,'y'),m.w.values
    # Least-squares nonincreasing endpoint fit pools inverted endpoints.
    z = y.copy()
    bad = z[:,0]<z[:,2]
    z[bad,0] = z[bad,2] = z[bad][:,[0,2]].mean(1)
    # Pair shortest spans with longest spans, independent of durations.
    order = np.argsort(m.span.values,kind='stable')
    ids = np.column_stack((order[:len(m)//2],order[::-1][:len(m)//2])).ravel()
    return pd.DataFrame([dict(check=name,r=r,**test(v,q,r))
        for name,v,q in [('nonpositive',z,w),('distant',y[ids],w[ids])] for r in (1,2)])

def grid(m,B=10000):
    rng = np.random.default_rng(503127)
    p,k,s,T,e,x,y = [matrix(m,c) for c in ('p','k','s','T','err','x','y')]
    w = m.w.values
    a = m.a.values[:,None]*p**(2/3)
    cap = (1+k)/a
    phase = np.pi*T*(10/s)**2/(24*p)
    assert (phase<np.pi/2).all()
    limit2 = (cap**2-np.sin(phase)**2)/np.cos(phase)**2
    possible = (limit2>0).all(1)
    mask = possible & swap(possible)
    limit = np.sqrt(limit2[mask])
    p,e,x,y,w,cap = [v[mask] for v in (p,e,x,y,w,cap)]
    obs = test(y,w,1)
    n = len(w)//2
    assert n==obs['n'] and B%200==0
    output = []
    for deg in [0,.05,.10,.15,.20,.25,.5,1.,2.,.7,1.5]:
        counts = np.zeros((5,3),int)
        for batch in range(B//200):
            c = draw(limit,np.radians(deg),rng,200)
            dur = 24*p/np.pi*np.arcsin(np.sqrt((cap**2-c*c)/(1-c*c)))
            noisy = dur+rng.normal(size=dur.shape)*e
            syn = x*np.sin(np.pi*noisy/(24*p))**2
            flips = rng.choice([-1,1],size=(200,n))
            u = rng.random((200,n))
            reject = []
            for r in (1,2):
                real = pairs(loss(y,swap(w),r)-loss(y,w,r))
                simulated = pairs(loss(syn,swap(w),r)-loss(syn,w,r))
                assert np.all(abs(simulated)>1e-12) and np.all(abs(real)>1e-12)
                wins = np.where(u[None,:,:]<np.arange(5)[:,None,None]/4,
                                simulated>0,real*flips>0).sum(2)
                reject.append(binom.sf(wins-1,n,.5)<=.025)
                if r==1:
                    counts[:,0] += wins.sum(1)
                    counts[:,1] += (wins<=obs['wins']).sum(1)
            counts[:,2] += np.logical_or(*reject).sum(1)
        for j,(wins,tail,recovered) in enumerate(counts):
            ci = binomtest(recovered,B).proportion_ci()
            mc = binomtest(tail,B).proportion_ci()
            output.append(dict(sigma=deg,f=j/4,n=n,observed=obs['wins'],repeats=B,
                mean_win=wins/(B*n),tail_count=tail,p_lower=(tail+1)/(B+1),
                tail_lo=mc.low,tail_hi=mc.high,excluded=(tail+1)/(B+1)<=.05,
                rejections=recovered,power=recovered/B,lo=ci.low,hi=ci.high))
    return pd.DataFrame(output).sort_values(["sigma","f"]).reset_index(drop=True)
