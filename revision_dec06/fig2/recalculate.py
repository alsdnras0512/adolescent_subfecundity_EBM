from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import csv
import sys

ROOT = Path(__file__).resolve().parents[2]
ARTICLE = ROOT / '03_outputs/fecundability_article_v2'
sys.path.insert(0, str(ARTICLE / 'analysis'))
from study import Environment, DENSE
import numpy as np

OUT=Path(__file__).resolve().parent

def write(name, rows):
    with (OUT/name).open('w',encoding='utf-8',newline='') as file:
        writer=csv.DictWriter(file,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def joint(f):
    return f['pJ']>1e-6 and f['pJ']<f['pA']-1e-6 and f['pA']<1-1e-6 and f['gain_joint']>1e-8

def fit_at(shape,r,s0,delta,dense=False):
    env=Environment(60,.8,r,shape,0.,**({'grid':DENSE} if dense else {}))
    try:
        fit=env.fit(s0,delta,1)
        diff=np.exp(-3/36)-np.exp(-12/36) if shape=='exp' else 12/(12+36*np.log(2))-3/(3+36*np.log(2))
        fit['gap12_3_pp']=100*diff*delta*fit['C_high']
        fit['months12_3']=60*diff*(fit['C_high']-fit['C_low'])
        fit['offspring_survival']=fit['W']/fit['N']
        fit['uncond_P5_low']=1-(1-fit['h_low'])**60
        fit['uncond_P5_high']=1-(1-fit['h_high'])**60
        fit['joint']=joint(fit)
        return fit
    finally:
        env.close()

def at_r(job):
    shape,r=job
    return [fit_at(shape,float(r),s,round(.8-s,2)) for s in (.4,.3)]

def delta_grid():
    env=Environment(60,.8,.5,'exp',0.)
    try:
        return [env.fit(.4,d,1) for d in np.linspace(0,.6,61)]
    finally:
        env.close()

def bisect_marks(axis,shape,points,coord):
    limits=[]
    fixed_s=.4
    def calculate(value,dense=False):
        return fit_at(shape,value if axis=='r' else .5,fixed_s,.4 if axis=='r' else value,dense)
    for first,second in zip(points,points[1:]):
        left,right=first[coord],second[coord]
        state=joint(first)
        if state==joint(second):
            continue
        while right-left>(.0005 if axis=='r' else .0002):
            mid=(left+right)/2
            if joint(calculate(mid))==state:
                left=mid
            else:
                right=mid
        lower=calculate(left-.001,True)
        upper=calculate(right+.001,True)
        assert joint(lower)==state and joint(upper)!=state
        limits.append(dict(axis=axis,shape=shape,lo=left,hi=right,enter=not state,
                           checked_lo=left-.001,lo_joint=joint(lower),checked_hi=right+.001,hi_joint=joint(upper)))
    return limits

if __name__=='__main__':
    with ProcessPoolExecutor(4) as pool:
        deltas=pool.submit(delta_grid)
        rows=[f for fits in pool.map(at_r,product(('exp','hyper'), np.linspace(.05,1,39))) for f in fits]
        dr=deltas.result()
    write('curves.csv',rows)
    write('delta_curve.csv',dr)
    limits=[]
    for shape in ('exp','hyper'):
        sel=[f for f in rows if f['shape']==shape and f['s0']==.4]
        limits.extend(bisect_marks('r',shape,sel,'r'))
    limits.extend(bisect_marks('delta','exp',dr,'delta'))
    write('joint_boundaries.csv',limits)
