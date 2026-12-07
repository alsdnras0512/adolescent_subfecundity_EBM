"""Sensitivity to calibration and speed, local thresholds and observable contrasts."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import product
import numpy as np
from study import Environment, GRID, DENSE, write_rows

def alt_fit(job):
    d,p5,r,shape,active,k,reference=job
    env=Environment(d,p5,r,shape,active,k=k,reference=(reference,reference))
    try:
        return [dict(reference_p=reference,**env.fit(s0,round(.8-s0,2),presence))
                for s0,presence in product((.3,.4),(0,1))]
    finally:
        env.close()

def positive(row,kind):
    if kind=="age": return row["gain_age"]>1e-8 and row["pJ"]<row["pA"]-1e-6
    if kind=="adult": return row["gain_adult"]>1e-8 and row["pA"]<1-1e-6
    if kind=="joint":
        return positive(row,"age") and positive(row,"adult") and row["pJ"]>1e-6 and row["gain_positiveJ"]>1e-8
    raise ValueError(kind)

def observable(row):
    diff=np.exp(-3/36)-np.exp(-12/36) if row["shape"]=="exp" else 12/(12+36*np.log(2))-3/(3+36*np.log(2))
    row["survival_12_minus_3_pp"]=100*diff*row["delta"]*(row["C_high"] if row["presence"] else 1)
    row["father_months_12_minus_3"]=60*diff*(row["C_high"]-row["C_low"])
    return row

def cut(job):
    axis,shape,presence,r_target=job
    axis_values=np.linspace(.05,1.,39) if axis=="r" else np.linspace(0.,.7,71)
    env=None if axis=="r" else Environment(60,.8,r_target,shape,0,grid=GRID)
    @lru_cache(None)
    def one(t):
        current=env if env is not None else Environment(60,.8,t,shape,0)
        try:
            return observable(current.fit(.3,t if axis=="delta" else .5,presence))
        finally:
            if current is not env: current.close()
    samples=[one(float(t)) for t in axis_values]
    boundaries=[]
    for kind in ("adult","age","joint"):
        for lo,hi in zip(axis_values,axis_values[1:]):
            low=positive(one(float(lo)),kind); high=positive(one(float(hi)),kind)
            if low==high:continue
            while hi-lo> (.0005 if axis=="r" else .0002):
                mid=(lo+hi)/2
                if positive(one(float(mid)),kind)==low: lo=mid
                else: hi=mid
            inside=one(float(hi if high else lo))
            boundaries.append(dict(axis=axis,shape=shape,presence=presence,r_anchor=r_target,kind=kind,
                                   lo=lo,hi=hi,enter=int(high),
                                   survival_gap_pp=inside["survival_12_minus_3_pp"],
                                   care_month_gap=inside["father_months_12_minus_3"],
                                   pJ=inside["pJ"],pA=inside["pA"]))
    if env is not None:env.close()
    return [dict(axis=axis,r_anchor=r_target,**v) for v in samples],boundaries

if __name__=="__main__":
    jobs=[(d,p,r,s,a,k,ref) for d,p,s,a in product((24,36,48,60),(.2,.5,.8),("exp","hyper"),(0,1))
          for r,k,ref in [(1,5,.2),(.25,5,.2),(1,20,.2),(.25,20,.2),(.25,10,.1),(.25,10,.4)]]
    with ProcessPoolExecutor(8) as pool:
        rows=[v for batch in pool.map(alt_fit,jobs) for v in batch]
        cuts=[("r",s,p,1.) for s,p in product(("exp","hyper"),(0,1))]
        cuts.extend(("delta",s,p,r) for s,p,r in product(("exp","hyper"),(0,1),(1.,.5,.25,.1)))
        outputs=list(pool.map(cut,cuts))
    write_rows("sensitivity.csv",rows)
    write_rows("local_curves.csv",[r for curve,_ in outputs for r in curve])
    write_rows("boundaries.csv",[r for _,edges in outputs for r in edges])
