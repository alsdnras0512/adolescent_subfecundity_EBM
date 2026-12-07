"""Balanced relative-gain sweep for the Table 3 environments and matched absolute-survival checks."""
from concurrent.futures import ProcessPoolExecutor
from argparse import ArgumentParser
from functools import partial
from itertools import product
from study import Environment, write_rows

def fit(settings, benchmark_only=False):
    duration, loss, ratio, curve, access, recovery = settings
    env = Environment(duration, loss, ratio, curve, access, meanR=recovery)
    try:
        # Winking & Gurven (2011), Table 1. Illustration assumes proportional hazards.
        father_present = .81
        father_absent = father_present ** 2.54
        cases = [('benchmark', father_absent, father_present - father_absent)]
        if not benchmark_only:
            cases += [('relative', .3, .075*i) for i in range(9)]
            cases += [('absolute', s0, delta) for s0,delta in product((.30,.50,.70), (0.,.10,.20,.30))]
            cases += [('scale', x, y) for x,y in ((.24,.40),(.35,.10),(.35,.05),(.425,.025))]
        return [dict(design=design, relative_gain=delta/s0, **env.fit(s0,delta,pr))
                for design,s0,delta in cases for pr in (0,1)]
    finally:
        env.close()
if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--benchmark-only', action='store_true')
    args = parser.parse_args()
    jobs=product((36,60),(.2,.5,.8),(1.,.5),('exp','hyper'),(0.,.25,1.),(22,34))
    with ProcessPoolExecutor(8) as pool:
        results=[row for batch in pool.map(partial(fit, benchmark_only=args.benchmark_only), jobs) for row in batch]
    if not args.benchmark_only:
        write_rows('survival_balance.csv',[row for row in results if row['design'] != 'benchmark'])
    write_rows('survival_external_benchmark.csv',[row for row in results if row['design'] == 'benchmark'])
    print(len(results),flush=True)

