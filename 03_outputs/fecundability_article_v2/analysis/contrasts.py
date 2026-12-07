from concurrent.futures import ProcessPoolExecutor
from itertools import product
from functools import lru_cache
import numpy as np
from study import Environment,GRID,DENSE,write_rows
def capfit(job):
    shape,pr,s0,delta,cap=job
    env=Environment(60,.8,.5,shape,0.,meanR=34,encounter=.2)
    raw=env.raw
    try:
        @lru_cache(maxsize=16000)
        def scaled(j,a):return raw(cap*j,cap*a)
        env.raw=scaled
        env.mesh=np.array([[scaled(j,a)[:2] for a in env.axis] for j in env.axis])
        res=env.fit(s0,delta,pr)
        return dict(shape=shape,presence=pr,s0=s0,delta=delta,cap=cap,pJ=res['pJ']*cap,pA=res['pA']*cap,W=res['W'],W_at_adult_cap=res['W_fullA'],gain_adult=res['gain_adult'],gain_joint=res['gain_joint'])
    finally:
        env.close()
def singlecurve(job):
    R,j,a=job
    H=(336,348,360,372,384);months=np.arange(1,376);weights=np.mean([months+9<=h for h in H],axis=0)
    ds=np.arange(385); p=np.where(months[:,None]<=ds[None,:],j,a)
    future=np.zeros((376+55,len(ds))); given=np.zeros_like(p)
    for t in range(375,0,-1):
        given[t-1]=weights[t-1]+sum(future[t+10+rec] for rec in [R-6,R,R+6])/3
        future[t]=p[t-1]*given[t-1]+(1-p[t-1])*future[t+1]
    first=p*np.vstack([np.ones(len(ds)),np.cumprod(1-p[:-1],axis=0)])
    by_time=first*given
    N=by_time.sum(axis=0)
    out=[]
    for shape,q in [('exp',-np.expm1(-months/36)),('hyper',months/(months+36*np.log(2)))]:
        B=q@by_time
        for s0,delta in ((.3,.5),(.4,.4),(.7,0),(.7,.1),(.7,.2),(.85,.05)):
            W=s0*N+delta*B; d=int(W.argmax())
            threshold=np.min(np.divide(s0*(N[0]-N[1:]),B[1:]-B[0],out=np.full(len(ds)-1,np.inf),where=B[1:]-B[0]>0))
            out.append(dict(meanR=R,pJ=j,pA=a,shape=shape,s0=s0,delta=delta,d=d,N=N[d],W=W[d],W0=W[0],N0=N[0],delta_min=threshold))
    return out
if __name__=='__main__':
    with ProcessPoolExecutor(6) as pool:
        co=[(sh,pr,s,de,cap) for sh,pr,(s,de),cap in product(('exp','hyper'),(0,1),((.3,.5),(.7,.2)),(.3,.4,1.))]
        write_rows('ceiling.csv',list(pool.map(capfit,co)))
        write_rows('model1_new.csv',[v for group in pool.map(singlecurve,product((22,34),(.01,.02,.05),(.15,.2,.3))) for v in group])

