"""Repeat the main endpoint contrast under the two earlier timing schedules."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from study import run, write_rows

if __name__=="__main__":
    jobs=list(product((24,36,48,60),(.2,.5,.8),(1.,.25),("exp","hyper"),(0,1),(0,1)))
    with ProcessPoolExecutor(8) as pool:
        write_rows("schedules.csv",[row for batch in pool.map(run,jobs) for row in batch])
