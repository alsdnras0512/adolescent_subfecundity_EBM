"""Nested baseline, denser optimization, an independent triangle search, and person-level validation."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.ndimage import maximum_filter
from study import Environment, DENSE, HERE, write_rows

def dense_check(job):
    keys,records=job
    d,p,r,shape,active=keys
    env=Environment(d,p,r,shape,active,grid=DENSE)
    out=[]
    for old in records:
        new=env.fit(old["s0"],old["delta"],old["presence"],[(old["pJ"],old["pA"])])
        out.append(dict(**{k:old[k] for k in ("d","P5","r","shape","active","s0","presence")},
                        W_diff=new["W"]-old["W"],reverse_diff=new["W_reverse"]-old["W_reverse"],
                        cap_diff=new["W_fullA"]-old["W_fullA"],zero_diff=new["W_zeroJ"]-old["W_zeroJ"],
                        adult_status_match=(new["gain_adult"]>1e-8)==(old["gain_adult"]>1e-8),
                        joint_status_match=(new["gain_joint"]>1e-8)==(old["gain_joint"]>1e-8)))
    env.close()
    return out

def simulate(row,seed,n=60000):
    rng=np.random.default_rng(seed)
    horizon=rng.choice([336,348,360,372,384],n)
    kind=np.full(n,-1,dtype=int)   # -1 single, -2 evaluating, 0 low, 1 high
    due=np.zeros(n,int)
    free=np.ones(n,int)
    age=np.zeros(n,int)
    births=np.zeros(n); high=np.zeros(n); new=np.zeros(n); adult_later=np.zeros(n)
    months=np.zeros(n); fitness=np.zeros(n)
    hazards=np.array([row.h_low,row.h_high])
    for t in range(1,376):
        valid=t+9<=horizon
        eligible=free<=t
        kind[(kind>=0)&(due==t)]=-1
        meetings=valid&(kind==-1)&(eligible|bool(row.active))&(rng.random(n)<.2)
        kind[meetings]=-2; age[meetings]=0
        age[kind==-2]+=1
        p=row.pJ if t<=row.d else row.pA
        pregnant=valid&eligible&(kind!=-1)&(rng.random(n)<p)
        founders=pregnant&(kind==-2)
        a=age[founders]
        q=-np.expm1(-a*row.k/360) if row["shape"]=="exp" else a/(a+360*np.log(2)/row.k)
        kind[founders]=(rng.random(len(a))<q).astype(int)
        due[founders]=t+rng.geometric(hazards[kind[founders]])
        if t>row.d:adult_later[founders&(births>0)]+=1
        new[founders]+=1
        births[pregnant]+=1
        high[pregnant]+=(kind[pregnant]==1)
        actual_months=np.clip(due[pregnant]-(t+9),0,60)
        months[pregnant]+=actual_months
        scale=actual_months/60 if row.presence else 1
        fitness[pregnant]+=row.s0+row.delta*(kind[pregnant]==1)*scale
        free[pregnant]=t+10+rng.choice([28,34,40],int(pregnant.sum()))
    out=[]
    for name,arr,target in [("W",fitness,row.W),("N",births,row.N),("high_births",high,row.high_births),
                            ("new_bonds",new,row.new_bonds),("adult_repartner",adult_later,row.adult_repartner),
                            ("total_father_months",months,row.mean_father_months*row.N)]:
        se=arr.std(ddof=1)/np.sqrt(n)
        out.append(dict(seed=seed,people=n,shape=row["shape"],r=row.r,active=row.active,presence=row.presence,
                        metric=name,expected=target,simulated=arr.mean(),SE=se,z=(arr.mean()-target)/se))
    return out

def triangle(row):
    env=Environment(int(row.d),row.P5,row.r,row["shape"],int(row.active))
    val=row.delta*(env.highcare if row.presence else 1.)
    def loss(t):
        j,f=t; low,high,*_=env.raw(j,j*f)
        return -(row.s0*(low+high)+val*high)
    base=np.unique(np.r_[np.linspace(0,1,19),.01,.03,.06,.10,.15])
    mesh=np.array([[-loss((j,f)) for f in base] for j in base])
    best=mesh.max()
    for i,j in np.argwhere(mesh==maximum_filter(mesh,3,mode="nearest")):
        if i==0 and j>0: continue
        opt=minimize(loss,(base[i],base[j]),method="L-BFGS-B",bounds=((0,1),(0,1)),
                     options=dict(ftol=2e-15,gtol=2e-9))
        best=max(best,-opt.fun)
    env.close()
    return float(best-row.W_reverse)

if __name__=="__main__":
    full=pd.read_csv(HERE/"factorial.csv")
    jobs=[(keys,part.to_dict("records")) for keys,part in full.groupby(["d","P5","r","shape","active"])]
    with ProcessPoolExecutor(8) as pool: dense=[v for batch in pool.map(dense_check,jobs) for v in batch]
    write_rows("grid_checks.csv",dense)
    reference=pd.read_csv(HERE/"original_baseline.csv")
    common=full[full.r==1].merge(reference,on=["d","P5","shape","active","s0","presence"])
    assert len(common)==192
    mc=[]
    for i,(r,shape,pr,active) in enumerate([(1,"exp",1,0),(.50,"exp",1,0),(.25,"hyper",1,0),(.10,"hyper",0,1)]):
        row=full.query("d==60 and P5==.8 and s0==.3 and r==@r and shape==@shape and presence==@pr and active==@active").iloc[0]
        mc.extend(simulate(row,261124+i))
    write_rows("individual_checks.csv",mc)
    tri=[triangle(row) for _,row in full.sample(24,random_state=261124).iterrows()]
    data=dict(original_cells=len(common),original_max_W_error=abs(common.W-common.original_W).max(),
              max_calibration_residual=full.calibration_error.abs().max(),
              independent_triangle_max_error=max(map(abs,tri)),dense_cells=len(dense),
              dense_max_W_difference=max(abs(d["W_diff"]) for d in dense),
              dense_adult_disagreements=sum(not d["adult_status_match"] for d in dense),
              dense_joint_disagreements=sum(not d["joint_status_match"] for d in dense),
              max_simulation_abs_z=max(abs(v["z"]) for v in mc))
    (HERE/"checks.json").write_text(json.dumps(data,indent=2,default=float),encoding="utf-8")
    print(data)
