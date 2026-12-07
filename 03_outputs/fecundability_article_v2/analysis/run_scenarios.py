from concurrent.futures import ProcessPoolExecutor
from itertools import product
from study import Environment, GRID, DENSE, write_rows

def fit(job):
    d,P5,r,shape,f,R,m,check=job
    env=Environment(d,P5,r,shape,f,grid=DENSE if check else GRID,meanR=R,encounter=m)
    try:
        return [dict(dense=check,**env.fit(s0,delta,pr))
                for (s0,delta),pr in product(((.30,.50),(.70,.20),(.70,.10),(.85,.05),(.70,0)),(0,1))]
    finally:
        env.close()
if __name__=='__main__':
    core=list(product((36,60),(.2,.5,.8),(1.,.5),('exp','hyper'),(0.,.25,1.),(22,34),(.2,),(0,)))
    encounters=list(product((60,),(.8,),(.5,),('exp','hyper'),(0.,.25),(22,34),(.1,1/3),(0,)))
    checks=list(product((60,),(.8,),(.5,),('exp','hyper'),(0.,.25),(22,34),(.2,),(1,)))
    with ProcessPoolExecutor(8) as pool:
        out=[row for batch in pool.map(fit,core+encounters+checks) for row in batch]
    write_rows('new_scenarios.csv',out)
    print(len(out),flush=True)

