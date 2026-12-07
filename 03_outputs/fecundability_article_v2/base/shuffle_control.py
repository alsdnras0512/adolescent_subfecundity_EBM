from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import product
import ctypes as ct
import os
import numpy as np
from study import Environment, HERE, D, write_rows

lib=ct.CDLL(str(HERE/("shuffle.dll" if os.name=="nt" else "shuffle.so")))
lib.shuffled.argtypes=[ct.c_void_p,D,D,D,ct.POINTER(D)]
lib.shuffled.restype=None

def run(job):
    d,p,r,shape,active=job
    env=Environment(d,p,r,shape,active)
    ref=env.raw(.2,.2)
    share=ref[3]/(ref[2]+ref[3])
    @lru_cache(maxsize=25000)
    def cohorts(j,a):
        out=(D*4)()
        lib.shuffled(env.ptr,j,a,share,out)
        return tuple(out)
    rows=[]
    for presence in (0,1):
        c0,c1=(env.lowcare,env.highcare) if presence else (1,1)
        def effective_counts(j,a):
            n0,n1,q0,q1=cohorts(j,a)
            weighted=q0*c0+q1*c1
            # Only the fitness columns from the shared optimizer are exported.
            return n0+n1-weighted,weighted,1-share,share,0.,0.,0.
        env.raw=lru_cache(maxsize=18000)(effective_counts)
        env.mesh=np.array([[env.raw(j,a)[:2] for a in env.axis] for j in env.axis])
        for s0 in (.3,.4):
            fit=env.fit(s0,round(.8-s0,2),False)
            rows.append({k:fit[k] for k in ("d","P5","r","shape","active","s0","pJ","pA","W","gain_age","gain_positiveJ","gain_adult","gain_joint")}
                        | dict(presence=presence,reference_stable_share=share,h_low=env.h,h_high=env.h*r))
    env.close()
    return rows

if __name__=="__main__":
    jobs=list(product((24,36,48,60),(.2,.5,.8),(1.,.25),("exp","hyper"),(0,1)))
    with ProcessPoolExecutor(6) as pool:
        write_rows("shuffle.csv",[row for batch in pool.map(run,jobs) for row in batch])
