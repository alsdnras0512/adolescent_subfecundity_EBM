from concurrent.futures import ProcessPoolExecutor
from itertools import product
from study import Environment,write_rows
def run(job):
    p5,r,shape=job
    env=Environment(60,p5,r,shape,0)
    try:
        return [env.fit(s0,de,pr) for s0,de in ((.30,.50),(.70,.20)) for pr in (0,1)]
    finally:env.close()
if __name__=='__main__':
    with ProcessPoolExecutor(8) as pool:
        values=[i/100 for i in range(5,91)]
        write_rows('dissolution_slices.csv',[v for group in pool.map(run,product(values,(1.,.5),('exp','hyper'))) for v in group])

