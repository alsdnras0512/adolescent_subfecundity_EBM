from concurrent.futures import ProcessPoolExecutor
from itertools import product
from study import Environment,write_rows
def run(job):
    shape,f=job
    env=Environment(60,.8,.5,shape,f)
    try:
        return [env.fit(s,de,1) for s,de in [(.3,.5),(.7,.20)]]
    finally:env.close()
if __name__=='__main__':
    with ProcessPoolExecutor(6) as pool:
        write_rows('partial_curve.csv',[v for rr in pool.map(run,product(('exp','hyper'),(0,.005,.01,.02,.025,.04,.05,.075,.1,.15,.2,.25,.5,.75,1))) for v in rr])

