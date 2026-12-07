"""Matched maximum survival comparisons for the revised tables and partial access figure."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import os
from pathlib import Path
import sys
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import pandas as pd
import numpy as np

HERE = Path(__file__).resolve().parent
ARTICLE = HERE.parents[1] / '03_outputs/fecundability_article_v2'
sys.path.insert(0,str(ARTICLE/'analysis'))
from study import Environment, DENSE
from contrasts import capfit

# A fixed maximum and 10-point increments, from no gain through the original large contrast.
FIXED = [(i/10, (8-i)/10) for i in range(3,9)]
OTHER = [(.70,0),(.70,.20),(.85,.05)]
PRIOR_B = (0,.005,.01,.02,.025,.04,.05,.075,.1,.15,.2,.25,.5,.75,1.)
# A finer grid close to zero distinguishes a narrow decline from a ceiling at all test values.
FINE_B = (.00025,.0005,.001,.002,.003,.004)

def partial_fit(job):
    shape,b = job
    env = Environment(60,.8,.5,shape,b,grid=DENSE)
    try:
        return [env.fit(s,de,1,extra_starts=((.14,.9),(.09,.73))) for s,de in [(0.4,0.4),(0.5,0.3),(0.3,0.5),(.7,.2)]]
    finally:
        env.close()

def build_tables():
    coef = pd.read_csv(ARTICLE/'analysis/model1_fixed_ceiling/coefficients.csv')
    dim=['meanR','pJ','pA','shape']
    opt=[] 
    for (s,de) in FIXED+OTHER:
        m=coef.assign(W=s*coef.N+de*coef.B)
        for key,grp in m.groupby(dim):
            base=grp.loc[grp.d.eq(0),'W'].item()
            x=grp.loc[grp.W.idxmax()]
            opt.append(dict(zip(dim,key),s0=s,delta=de,d=x.d,W=x.W,gain=x.W-base))
    m=pd.DataFrame(opt)
    old=pd.read_csv(ARTICLE/'analysis/model1_new.csv').merge(m,on=dim+['s0','delta'])
    assert len(old)==216 and (old.d_x==old.d_y).all() and max(abs(old.W_x-old.W_y))<2e-12
    t4=m.groupby(['s0','delta'],sort=False).agg(d_min=('d','min'),d_max=('d','max'),positive=('gain',lambda g:sum(g>1e-10)),W_min=('gain','min'),W_max=('gain','max')).reset_index()
    t4.to_csv(HERE/'table4.csv',index=False)

    # Absolute W and W/N scale with S0; the optimum and relative contrasts depend only on delta/S0.
    # Use existing matched 288-environment runs, including direct fits at the five original pairs.
    acc=pd.read_csv(ARTICLE/'analysis/new_scenarios.csv').query('dense==0 and encounter==.2')
    absgrid=pd.read_csv(ARTICLE/'analysis/survival_balance.csv').query('design=="absolute"')
    t5=[]
    for (s,de),(sref,dref) in zip(FIXED+OTHER,[(.3,.5),(.3,.3),(.5,.3),(.3,.1),(.7,.1),(.7,0),(.7,0),(.7,.2),(.85,.05)]):
        assert np.isclose(de/s,dref/sref)
        source=absgrid if (sref,dref) in [(.3,.3),(.5,.3),(.3,.1)] else acc
        g=source.loc[np.isclose(source.s0,sref)&np.isclose(source.delta,dref)]
        assert len(g)==len(g.drop_duplicates(['d','P5','r','shape','active','meanR','presence']))==288
        age=(g.pA-g.pJ>1e-6)&(g.gain_age>1e-8)
        pos=age&(g.pJ>1e-6)&(g.gain_positiveJ>1e-8)
        adult=(g.pA<1-1e-6)&(g.gain_adult>1e-8)
        joint=pos&adult&(g.gain_joint>1e-8)
        pooled=g.W/g.N*s/sref
        t5.append(dict(s0=s,delta=de,ratio=de/s,age=sum(age),positive=sum(pos),adult=sum(adult),joint=sum(joint),strong=sum(joint&(g.gain_joint>=.1)),surv_min=pooled.min(),surv_max=pooled.max()))
    t5=pd.DataFrame(t5)
    orig=pd.read_csv(ARTICLE/'selection/survival_original_pairs.csv').merge(t5,on=['s0','delta'])
    assert len(orig)==5 and all((orig[k+'_x']==orig[k+'_y']).all() for k in ['age','positive','adult','joint','strong'])
    t5.to_csv(HERE/'table5.csv',index=False)
    print(t4.to_string(index=False), t5.to_string(index=False), sep='\n',flush=True)

def main():
    build_tables()
    with ProcessPoolExecutor(4) as pool:
        fitlist=list(pool.map(partial_fit,product(('exp','hyper'),sorted(set(PRIOR_B+FINE_B)))))
        capped=list(pool.map(capfit,product(('exp','hyper'),(0,1),(.4,),(.4,),(.3,.4,1.))))
        capped+=list(pool.map(capfit,product(('exp','hyper'),(0,1),(.5,),(.3,),(.3,.4,1.))))
    pd.DataFrame(capped).to_csv(HERE/'cap_new.csv',index=False)
    curve=pd.DataFrame(row for block in fitlist for row in block)
    curve.to_csv(HERE/'partial_new.csv',index=False)
    prior=pd.read_csv(ARTICLE/'analysis/partial_curve.csv').merge(curve,on=['s0','delta','active','shape'])
    assert len(prior)==60 and max(abs(prior.W_x-prior.W_y))<2e-11
    print(curve.query('s0==.4 or s0==.5').pivot(index='active',columns=['shape','s0'],values='pA').to_string(),flush=True)

if __name__=='__main__':
    main()
