"""Directly optimize each new absolute pair over all 288 environments, checking ratio rescaling."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from calculate import ARTICLE, HERE, Environment, pd, np

def run(job):
    d,p5,r,sh,b,R=job
    env=Environment(d,p5,r,sh,b,meanR=R)
    try:
        return [env.fit(s,de,pr) for (s,de),pr in product(((.40,.40),(.60,.20),(.80,0.)),(0,1))]
    finally:
        env.close()

if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool:
        chunks=pool.map(run,product((36,60),(.2,.5,.8),(1.,.5),('exp','hyper'),(0.,.25,1.),(22,34)))
        direct=pd.DataFrame(x for c in chunks for x in c)
    direct.to_csv(HERE/'absolute_verify.csv',index=False)
    summary=pd.read_csv(HERE/'table5.csv')
    for (s,de),g in direct.groupby(['s0','delta']):
        item=summary.loc[np.isclose(summary.s0,s)&np.isclose(summary.delta,de)].iloc[0]
        age=(g.pA-g.pJ>1e-6)&(g.gain_age>1e-8)
        pos=age&(g.pJ>1e-6)&(g.gain_positiveJ>1e-8)
        ad=(g.pA<1-1e-6)&(g.gain_adult>1e-8)
        jn=pos&ad&(g.gain_joint>1e-8)
        pool=g.W/g.N
        assert list(map(sum,[age,pos,ad,jn,jn&(g.gain_joint>=.1)]))==list(item[['age','positive','adult','joint','strong']])
        assert abs(pool.min()-item.surv_min)<1e-8 and abs(pool.max()-item.surv_max)<1e-8
        print(s,de,len(g),'verified',flush=True)
