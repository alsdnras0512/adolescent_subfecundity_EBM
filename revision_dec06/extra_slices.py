"""Repeat the dissolution and near-optimum diagnostics at a common .80 survival ceiling."""
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import groupby, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARTICLE = HERE.parent / '03_outputs/fecundability_article_v2'
sys.path.insert(0, str(ARTICLE / 'base'))
from study import Environment, DENSE, GRID
from supplement import positive
import numpy as np

def write(path, rows):
    with (HERE / path).open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def one(job):
    p5, r, shape, dense = job
    env = Environment(60, p5, r, shape, 0, grid=DENSE if dense else GRID)
    try:
        out = []
        for pr in (0,1):
            opt = env.fit(.4,.4,pr,extra_starts=((.16,.91),(.003,.21)) if dense else ())
            for flag in ('joint','adult'):
                opt[flag] = int(positive(opt,flag))
            out.append(opt)
        return out
    finally:
        env.close()

def near(r):
    axis = np.unique(np.r_[0,np.geomspace(.0003,1,112),np.linspace(0,1,75)])
    env = Environment(60,.8,r,'exp',0, grid=DENSE)
    try:
        ref04 = env.fit(.4,.4,1,extra_starts=((.13,.7),))
        ref03 = env.fit(.3,.5,1)
        totals = np.array([[env.raw(j,a)[:2] for j in axis] for a in axis])
        ret=[]
        for ref in (ref04,ref03):
            vals = ref['s0']*totals.sum(axis=2) + ref['delta']*env.highcare*totals[:,:,1]
            i, j = np.where(vals>=.999*ref['W'])
            edge = np.argmax(vals[-1,:])
            from scipy.optimize import minimize_scalar
            def negative_edge(x):
                lo, hi = env.raw(float(x),1.)[:2]
                return -(ref['s0']*(lo+hi)+ref['delta']*env.highcare*hi)
            x = minimize_scalar(negative_edge,bounds=(axis[max(edge-1,0)],axis[min(edge+1,len(axis)-1)]),
                                method="bounded",options={"xatol":1e-13})
            hi_j = min([axis[edge],float(x.x),0.,1.],key=negative_edge)
            assert abs(-negative_edge(hi_j)-ref['W_fullA'])<1.e-9
            ret.append(dict(r=r,s0=ref['s0'],delta=ref['delta'],grid_Jmin=axis[j].min(),grid_Jmax=axis[j].max(),
                        grid_Amin=axis[i].min(),grid_Amax=axis[i].max(),u_in=bool(ref['W_fullA']>=.999*ref['W']),
                        J0_in=bool(ref['W_zeroJ']>=.999*ref['W']),J=ref['pJ'],A=ref['pA'],
                        W=ref['W'],cap_W=ref['W_fullA'],cap_J=hi_j,abs_gain=ref['W']-ref['W_fullA'],
                        rel_gain=ref['gain_adult'],axis_n=len(axis)))
        return ret
    finally: env.close()

def interval(seq,field):
    return [(k[0]['P5'],k[-1]['P5']) for b,z in groupby(seq,key=lambda v:bool(v[field])) if (k:=list(z)) and b]

def run():
    seedjobs=list(product((i/100 for i in range(5,91)),(1.,.5),('exp','hyper'),(False,)))
    with ProcessPoolExecutor(max_workers=4) as pool:
        results=[x for group in pool.map(one,seedjobs,chunksize=4) for x in group]
        assert len(results)==688
        write('table8_full.csv',results)
        near_results=[x for group in pool.map(near,(1.,.5,.1)) for x in group]
        write('table12_near.csv',near_results)
        old = list(csv.DictReader((ARTICLE/'base/near_optimum.csv').open(encoding='utf8')))
        for old_row,new_row in zip(old,[x for x in near_results if x['s0']==.3]):
            assert all(abs(float(old_row[o])-new_row[n])<1e-12 for o,n in
            [('grid_pJ_min','grid_Jmin'),('grid_pJ_max','grid_Jmax'),('grid_pA_min','grid_Amin'),('grid_pA_max','grid_Amax')])
        densejobs=set()
        rows=[]
        for r,shape,pr in product((1.,.5),('exp','hyper'),(0,1)):
            seq=sorted([x for x in results if (x['r'],x['shape'],x['presence'])==(r,shape,pr)],key=lambda x:x['P5'])
            for flag in ('joint','adult'):
                ranges=interval(seq,flag)
                rows.append(dict(r=r,shape=shape,presence=pr,trait=flag,intervals=ranges,positive_n=sum(x[flag] for x in seq)))
                for edgepair in ranges:
                    for ed in edgepair:
                        for i in (-1,0,1):
                            z=round(ed+i*.01,2)
                            if .05<=z<=.9:
                                densejobs.add((z,r,shape,True))
                for anchor in (.05,.50,.60,.70,.80,.90):
                    densejobs.add((anchor,r,shape,True))
        (HERE/'table8_intervals.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding='utf8')
        drows=[x for group in pool.map(one,sorted(densejobs),chunksize=3) for x in group]
        criteria=lambda x: (x['P5'],x['r'],x['shape'],x['presence'])
        by={criteria(x):x for x in results}
        assert all((x['joint'],x['adult'])==(by[criteria(x)]['joint'],by[criteria(x)]['adult']) for x in drows)
        assert max(abs(x['W']-by[criteria(x)]['W']) for x in drows)<2e-9
        print('Dense fits',len(drows),'verified, original 0.3/0.5 near projections reproduced.')
        print('Results',rows)

if __name__=='__main__':
    run()
