"""Run the matched Model 2 experiment. Build cooperative.cpp before running."""
import csv
import ctypes as ct
from functools import lru_cache
from itertools import product
from pathlib import Path
import multiprocessing as mp
import os
import sys

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy.ndimage import maximum_filter
from scipy.optimize import brentq, minimize, minimize_scalar

HERE=Path(__file__).resolve().parent
LIB=ct.CDLL(str(HERE/("cooperative.dll" if os.name=="nt" else "cooperative.so")))
D=ct.c_double
I=ct.c_int
LIB.configure.argtypes=[I,D,D,I,D,I,D,D,I]
LIB.configure.restype=ct.c_void_p
LIB.evaluate.argtypes=[ct.c_void_p,D,D,ct.POINTER(D)]
LIB.evaluate.restype=None
LIB.release.argtypes=[ct.c_void_p]
LIB.release.restype=None
GRID=np.array([0,.003,.009,.02,.035,.055,.08,.115,.16,.22,.30,.40,.54,.68,.82,.93,1.])
DENSE=np.unique(np.r_[GRID,np.linspace(0,1,36),.001,.015,.045,.095,.135,.185])
RATIOS=(1.,.75,.50,.25,.10)

def evaluate(ptr,j,a):
    output=(D*7)()
    LIB.evaluate(ptr,j,a,output)
    return tuple(output)

def care(h):
    return sum((1-h)**(9+a) for a in range(60))/60

class Environment:
    def __init__(self,d,p5,r,shape,active,schedule=2,k=10.,reference=(.2,.2),grid=GRID,encounter=.2,meanR=34):
        self.settings=dict(d=d,P5=p5,r=r,shape=shape,active=active,schedule=schedule,k=k,encounter=encounter,meanR=meanR)
        def config(h):
            return LIB.configure(d,h,r,shape=="hyper",active,schedule,k,encounter,meanR)
        def difference(h):
            ptr=config(h)
            n=evaluate(ptr,*reference)
            LIB.release(ptr)
            frac=n[3]/(n[2]+n[3])
            return 1-((1-frac)*(1-h)**60+frac*(1-r*h)**60)-p5
        self.h=1-(1-p5)**(1/60) if r==1 else brentq(difference,0,1,xtol=1e-14)
        self.cal_error=difference(self.h)
        self.ptr=config(self.h)
        self.raw=lru_cache(maxsize=18000)(lambda j,a:evaluate(self.ptr,j,a))
        self.lowcare=care(self.h)
        self.highcare=care(r*self.h)
        self.axis=grid
        self.mesh=np.array([[self.raw(j,a)[:2] for a in grid] for j in grid])
    def close(self):
        self.raw.cache_clear()
        LIB.release(self.ptr)

    def fit(self,s0,delta,presence,extra_starts=()):
        weight=delta*(self.highcare if presence else 1.)
        def w(j,a):
            low,high,*_=self.raw(float(j),float(a))
            return s0*(low+high)+weight*high
        grid=self.mesh.sum(axis=2)*s0+self.mesh[:,:,1]*weight
        axis=self.axis
        candidates=[]
        def save(j,a):
            candidates.append((w(j,a),float(j),float(a)))
        def loss(x):
            return -w(*x)
        def refine(j,a):
            result=minimize(loss,(j,a),method="L-BFGS-B",bounds=((0,1),(0,1)),
                            options=dict(ftol=2e-15,gtol=2e-9,maxiter=100,maxls=40))
            save(*result.x)
        lines=[lambda v:(0.,v),lambda v:(v,1.),lambda v:(v,v),lambda v:(1.,v),lambda v:(v,0.)]
        edges=[]
        edge_axis=np.unique(np.r_[axis,DENSE,np.linspace(0,1,65)])
        for line in lines:
            vals=np.array([w(*line(t)) for t in edge_axis])
            idx=np.flatnonzero(vals==maximum_filter(vals,3,mode="nearest"))
            best=-np.inf
            for i in idx:
                if i and vals[i]==vals[i-1] and i+1<len(vals) and vals[i+1]==vals[i]: continue
                lo,hi=edge_axis[max(0,i-1)],edge_axis[min(len(edge_axis)-1,i+1)]
                opt=minimize_scalar(lambda t:-w(*line(t)),bounds=(lo,hi),method="bounded",
                                    options=dict(xatol=5e-11))
                for t in (edge_axis[i],opt.x):
                    save(*line(t))
                    best=max(best,w(*line(t)))
            edges.append(best)
        peaks=np.argwhere(grid==maximum_filter(grid,3,mode="nearest"))
        for i,j in peaks:
            save(axis[i],axis[j])
            refine(axis[i],axis[j])
        # Near-flat ridges can have an attraction basin between two grid rows.
        for j,a in [(.015,.14),(.06,.45),(.04,.82),*extra_starts]:
            refine(j,a)
        for val,j,a in candidates:
            if j==0.: edges[0]=max(edges[0],val)
            if a==1.: edges[1]=max(edges[1],val)
            if j==a: edges[2]=max(edges[2],val)
            if j==1.: edges[3]=max(edges[3],val)
            if a==0.: edges[4]=max(edges[4],val)
        # The triangle j>=a contains unconstrained local maxima and its three edges.
        best_reverse=max([edges[2],edges[3],edges[4]]+
                         [v for v,j,a in candidates if j>=a])
        v,j,a=max(candidates)
        # Numerical ties on a physical boundary are represented by that boundary.
        if a>1-1e-7 and abs(v-edges[1])<1e-11: a=1.
        if j<1e-7 and abs(v-edges[0])<1e-11: j=0.
        low,high,nl,nh,al,ah,first_a=self.raw(j,a)
        total=low+high
        def gain(rest):
            return max(0.,100*(v/rest-1))
        r=self.settings["r"]
        return dict(**self.settings,s0=s0,delta=delta,presence=int(presence),
                    h_low=self.h,h_high=r*self.h,calibration_error=self.cal_error,
                    pJ=j,pA=a,W=v,N=total,high_births=high,new_bonds=nl+nh,
                    adult_repartner=al+ah-first_a,high_share_new=nh/(nl+nh),
                    realized_P5=1-(nl*(1-self.h)**60+nh*(1-r*self.h)**60)/(nl+nh),
                    C_low=self.lowcare,C_high=self.highcare,
                    mean_father_months=(low*self.lowcare+high*self.highcare)*60/total,
                    W_reverse=best_reverse,W_zeroJ=edges[0],W_fullA=edges[1],
                    gain_age=gain(best_reverse),gain_positiveJ=gain(edges[0]),
                    gain_adult=gain(edges[1]),gain_joint=gain(max(best_reverse,*edges[:2])))

def run(job):
    env=Environment(*job)
    try:
        return [env.fit(s0,round(.8-s0,2),pr) for s0,pr in product((.3,.4),(0,1))]
    finally:
        env.close()

def write_rows(path,rows):
    with open(HERE/path,"w",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

if __name__=="__main__":
    jobs=list(product((24,36,48,60),(.2,.5,.8),RATIOS,("exp","hyper"),(0,1)))
    with mp.Pool(8) as pool:
        rows=[row for batch in pool.imap_unordered(run,jobs) for row in batch]
    rows.sort(key=lambda x:tuple(x[n] for n in ("d","P5","shape","active","s0","presence","r")))
    write_rows("factorial.csv",rows)
    print(len(rows),"fits",flush=True)
