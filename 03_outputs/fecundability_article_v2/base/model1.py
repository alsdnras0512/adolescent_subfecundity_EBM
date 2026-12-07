"""Enumerate every admissible low-fecundability duration; counts births at t+9."""
from pathlib import Path
import csv,itertools
import numpy as np
HERE=Path(__file__).resolve().parent
def curves(horizons=(360,),recoveries=(34,)):
    last=max(horizons)-9
    months=np.arange(1,last+1)
    weight=np.mean([months+9<=h for h in horizons],axis=0)
    qexp=-np.expm1(-months/36)
    qhyp=months/(months+36*np.log(2))
    rows=[]
    for d in range(max(horizons)+1):
        p=np.where(months<=d,.02,.20)
        first=p*np.r_[1.,np.cumprod(1-p[:-1])]
        vals=np.zeros(last+max(recoveries)+12);at=np.empty(last)
        # Expected downstream births include the current pregnancy only when delivery is in-window.
        for t in range(last,0,-1):
            at[t-1]=weight[t-1]+sum(vals[t+10+r] for r in recoveries)/len(recoveries)
            vals[t]=p[t-1]*at[t-1]+(1-p[t-1])*vals[t+1]
        birth=first*at
        rows.append((d,birth.sum(),birth@qexp,birth@qhyp,first@(months*weight)/(first@weight)))
    return rows
if __name__=='__main__':
    with (HERE/'model1_curves.csv').open('w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['timing','d','N','Bexp','Bhyper','T_given_birth'])
        for k,H,R in [('fixed',(360,),(34,)),('horizon',(336,348,360,372,384),(34,)),
                      ('both',(336,348,360,372,384),(28,34,40))]:
            for row in curves(H,R):wr.writerow((k,*row))

