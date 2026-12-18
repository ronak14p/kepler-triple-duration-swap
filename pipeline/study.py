import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import binom, binomtest

def sample():
    d=pd.read_csv('data/dr25.csv').sort_values(['kepid','koi_period'])
    assert d.kepoi_name.is_unique
    g=d.groupby('kepid')
    t=d[(g.cumcount()<3)&(g.kepid.transform('size')>=3)]
    col=lambda name:t['koi_'+name].to_numpy().reshape(-1,3)
    p,k,s=map(col,['period','ror','model_snr'])
    dur,err=col('duration'),col('duration_err1')
    x=p**(4/3)/(1+k)**2
    ok=((p>0)&(dur>0)&(err>0)&(s>=10)&(k>0)&(k<0.15)).all(1)&(np.diff(x)>0).all(1)
    h=pd.DataFrame(dict(kepid=t.kepid.unique(),span=p[:,2]/p[:,0],sn=s.min(1),
        w=(x[:,1]-x[:,0])/(x[:,2]-x[:,0]),
        clean=((col('score')>=.9)&(col('dicco_msky')<3*col('dicco_msky_err'))).all(1),
        confirmed=(col('disposition')=='CONFIRMED').all(1)))
    for prefix,arr in zip(['p','k','s','T','err','x'],[p,k,s,dur,err,x]):
        for j in range(3): h[prefix+str(j+1)]=arr[:,j]
    h['a']=4.2083*col('smass')[:,0]**(1/3)/col('srad')[:,0]
    return h[ok].reset_index(drop=True),dict(rows=len(d),hosts=d.kepid.nunique(),triples=len(h),eligible=int(ok.sum()))

def match(h):
    z=np.log(h[['span','sn']].to_numpy())
    z=(z-z.mean(0))/z.std(0)
    dist=cdist(z,z)
    dist[np.tril_indices(len(h))]=np.inf
    ids=[]
    while dist.min()<=.75:
        i,j=np.unravel_index(dist.argmin(),dist.shape)
        ids.extend([i,j])
        dist[[i,j],:]=dist[:,[i,j]]=np.inf
    return h.iloc[ids].reset_index(drop=True)

def swap(v):
    return v.reshape(*v.shape[:-1],-1,2)[...,::-1].reshape(v.shape)

def loss(y,w,r):
    u,v,q=np.moveaxis(y,-1,0)
    return np.abs((v-u-w*(q-u))/((u+q)/2))**r

def pairs(a):
    return a.reshape(*a.shape[:-1],-1,2).mean(-1)

def test(y,w,r):
    a,b=loss(y,w,r),loss(y,swap(w),r)
    delta=pairs(b-a)
    n=int((abs(delta)>1e-12).sum())
    wins=int((delta>1e-12).sum())
    ci=binomtest(wins,n).proportion_ci()
    return dict(n=n,wins=wins,lo=ci.low,hi=ci.high,p=binom.sf(wins-1,n,.5),
        adj=min(1.,2*binom.sf(wins-1,n,.5)),own=a.mean(),other=b.mean(),
        med=np.median(a),gain=delta.mean(),minloo=(delta.sum()-delta.max())/(len(delta)-1),
        maxloo=(delta.sum()-delta.min())/(len(delta)-1))

def matrix(m,name):
    return m[[name+str(i) for i in range(1,4)]].to_numpy()

def inject(m,y,w,rng,B=4000):
    p,k,s,T,e,x=[matrix(m,c) for c in ('p','k','s','T','err','x')]
    a=m.a.to_numpy()[:,None]*p**(2/3)
    cap=((1+k)/a).min(1)
    assert (a>1+k).all()
    output=[]
    for f in [0,.25,.5,.75,1]:
        counts=np.zeros(3,int)
        for batch in range(B//100):
            shape=(100,len(m)//2)
            # Break the empirical assignment by one random flip per pair.
            flip=np.repeat(rng.random(shape)<.5,2,axis=1)
            label=np.where(flip,swap(w),w)
            active=rng.random(shape)<f
            label=np.where(np.repeat(active,2,axis=1),w,label)
            c=rng.random((100,len(m),1))*cap[:,None]
            sim=24*p/np.pi*np.arcsin(np.sqrt((((1+k)/a)**2-c*c)/(1-c*c)))
            passed=pairs((s*np.sqrt(sim/T)>=10).all(-1))==1
            noisy=sim+rng.normal(size=sim.shape)*e
            syn=x*np.sin(np.pi*noisy/(24*p))**2
            yy=np.where(np.repeat(active,2,axis=1)[...,None],syn,y)
            keep=~active|passed
            counts[2]+=keep.sum()
            reject=[]
            for r in (1,2):
                diff=pairs(loss(yy,swap(label),r)-loss(yy,label,r))
                n=((abs(diff)>1e-12)&keep).sum(1)
                wins=((diff>1e-12)&keep).sum(1)
                reject.append(binom.sf(wins-1,n,.5)<=.025)
            counts[0]+=np.logical_or(*reject).sum()
            counts[1]+=reject[0].sum()
        ci=binomtest(counts[0],B).proportion_ci()
        output.append(dict(f=f,retained=counts[2]/B,rejections=counts[0],power=counts[0]/B,
                           lo=ci.low,hi=ci.high,absolute=counts[1]/B))
    return pd.DataFrame(output),np.median(cap)

def run():
    h,meta=sample()
    m=match(h)
    p,T,x=[matrix(m,c) for c in ('p','T','x')]
    y=x*np.sin(np.pi*T/(24*p))**2
    w=m.w.to_numpy()
    for j in range(3): m['y'+str(j+1)]=y[:,j]
    m['pair']=np.arange(len(m))//2+1
    meta.update(matched=len(m),decreasing=int((y[:,0]>y[:,2]).sum()),
        gap=np.median(abs(w-swap(w))),spanratio=np.median(np.exp(abs(np.log(m.span/swap(m.span.values))))),
        snratio=np.median(np.exp(abs(np.log(m.sn/swap(m.sn.values))))))
    results=[]
    for name,flag in [('all',np.ones(len(m),bool)),('clean',m.clean.values),
                      ('confirmed',m.confirmed.values),('strong',m.sn.values>=15)]:
        mask=flag&swap(flag)
        for r in (1,2):
            results.append(dict(sample=name,r=r,**test(y[mask],w[mask],r)))
    sim,meta['cap']=inject(m,y,w,np.random.default_rng(81671))
    from pipeline.grid import grid,diagnostics
    extra = dict(grid=grid(m),diagnostics=diagnostics(m))
    meta.update(zip(["inner","middle","outer"],np.degrees(np.median(1/(m.a.values[:,None]*p**(2/3)),0))))
    return {'summary':pd.DataFrame([meta]),'matched':m,'tests':pd.DataFrame(results),'recovery':sim,**extra}
