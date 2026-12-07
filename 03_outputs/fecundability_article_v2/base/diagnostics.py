import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.optimize import minimize_scalar
from study import Environment,DENSE,HERE,write_rows
from supplement import positive

def main():
    full=pd.read_csv(HERE/"factorial.csv")
    color=["#196b75","#b0582a","#52469c"]
    fig,axes=plt.subplots(1,3,figsize=(12,4.3),layout="constrained",sharex=True,sharey=True)
    near=[];comp=[]
    axis=np.unique(np.r_[0,np.geomspace(.0003,1,112),np.linspace(0,1,75)])
    for ax,r in zip(axes,[1.,.5,.1]):
        env=Environment(60,.8,r,"exp",0)
        ref=env.fit(.3,.5,1)
        def getw(j,a):
            low,high,*_=env.raw(j,a)
            return .3*(low+high)+.5*env.highcare*high
        val=np.array([[getw(j,a) for j in axis] for a in axis])
        relative=np.maximum(0,100*(1-val/ref["W"]))
        colors=["#0e6763","#7eb7ab","#e1ece5","#eee6cd","#f3f0ea"]
        ax.contourf(100*axis,100*axis,relative,levels=[-1,.1,1,5,10,101],colors=colors)
        ax.contour(100*axis,100*axis,relative,levels=[.1,1],colors=["#153e40","#5c756d"],linewidths=.9)
        ax.plot(100*ref["pJ"],100*ref["pA"],marker="*",color="#a63822",ms=11,clip_on=False)
        ax.set(xlabel="Juvenile monthly probability (%)",title=f"Monthly hazard ratio r = {r:g}",xlim=(0,100),ylim=(0,100))
        ax.plot([0,100],[0,100],"--",lw=.7,color="#514c47")
        mask=relative<=.1
        a_idx,j_idx=np.where(mask)
        near.append(dict(r=r,grid_pJ_min=axis[j_idx].min(),grid_pJ_max=axis[j_idx].max(),
                         grid_pA_min=axis[a_idx].min(),grid_pA_max=axis[a_idx].max(),
                         cap_in_set=ref["W_fullA"]>=.999*ref["W"],zeroJ_in_set=ref["W_zeroJ"]>=.999*ref["W"]))
        # Inspect every local maximum on the adult=1 edge to recover the comparison strategy.
        vals=np.array([getw(j,1.) for j in axis])
        candidates=[(vals[i],axis[i]) for i in range(len(axis))]
        for i in range(1,len(axis)-1):
            if vals[i]>=max(vals[i-1],vals[i+1]):
                x=minimize_scalar(lambda j:-getw(j,1.),bounds=(axis[i-1],axis[i+1]),method="bounded",options={"xatol":1e-12})
                candidates.append((-x.fun,x.x))
        cap,capj=max(candidates)
        assert abs(cap-ref["W_fullA"])<1e-8
        for name,j,a in [("free",ref["pJ"],ref["pA"]),("adult_1",capj,1.)]:
            lo,hi,nl,nh,al,ah,fa=env.raw(j,a)
            comp.append(dict(r=r,strategy=name,pJ=j,pA=a,N=lo+hi,high_births=hi,new_bonds=nl+nh,
                             adult_repartner=al+ah-fa,W=getw(j,a)))
        env.close()
    axes[0].set_ylabel("Adult monthly probability (%)")
    labels=["≤0.1%", "0.1–1%", "1–5%", "5–10%", ">10%"]
    fig.legend([Patch(facecolor=c) for c in colors],labels,loc="outside lower center",
               ncol=5,title="Fitness loss relative to the optimum",frameon=False)
    fig.suptitle("Fitness near the optimum under presence-dependent care",fontsize=14)
    fig.savefig(HERE/"fitness_landscape.png",dpi=170)
    plt.close(fig)
    write_rows("near_optimum.csv",near)
    write_rows("cap_decomposition.csv",comp)
    cuts=pd.read_csv(HERE/"local_curves.csv").query("axis=='r' and presence==1").sort_values("r")
    fig,axes=plt.subplots(1,2,figsize=(9,4.3),layout="constrained")
    for (shape,group),col in zip(cuts.groupby("shape"),color):
        axes[0].plot(group.r,100*group.pA,"o-",color=col,ms=3,label=shape)
        axes[1].plot(group.r,group.gain_adult,"o-",color=col,ms=3,label=shape)
    for ax in axes:
        ax.invert_xaxis()
        ax.set_xlabel("Monthly hazard ratio r (stronger linkage to the right)")
        ax.grid(alpha=.15);ax.legend(frameon=False)
    axes[0].set_ylabel("Optimal adult monthly probability (%)")
    axes[1].set_ylabel("Fitness gain over optimized adult = 1 (%)")
    fig.suptitle("Effect of linking cooperation and bond duration",fontsize=14)
    fig.savefig(HERE/"adult_strategy.png",dpi=170)
    plt.close(fig)
    m1=pd.read_csv(HERE/"model1_curves.csv");records=[]
    for (timing,g) in m1.groupby("timing"):
        base=g.loc[g.d==0].iloc[0]
        for shape,col in [("exp","Bexp"),("hyper","Bhyper")]:
            diff=np.exp(-3/36)-np.exp(-12/36) if shape=="exp" else 12/(12+36*np.log(2))-3/(3+36*np.log(2))
            pos=g[(g.d>0)&(g[col]>base[col])]
            ratios=(base.N-pos.N)/(pos[col]-base[col])
            row=pos.loc[ratios.idxmin()]
            for s0 in (.3,.4):
                delta=s0*ratios.min()
                records.append(dict(timing=timing,shape=shape,s0=s0,tied_d=row.d,delta_break_even=delta,
                                    survival_gap_12v3_pp=100*diff*delta))
    write_rows("model1_break_even.csv",records)
    boundaries=pd.read_csv(HERE/"boundaries.csv")
    selected=boundaries.query("kind=='joint' and presence==1 and shape=='exp'")
    records=[]
    for _,edge in selected.iterrows():
        if edge.axis=="delta" and edge.r_anchor!=.5:continue
        for t in (edge.lo-.001,edge.hi+.001):
            r=t if edge.axis=="r" else .5
            delta=t if edge.axis=="delta" else .5
            env=Environment(60,.8,r,"exp",0,grid=DENSE)
            fit=env.fit(.3,delta,1)
            records.append(dict(axis=edge.axis,lo=edge.lo,hi=edge.hi,tested=t,join=positive(fit,"joint"),
                                pJ=fit["pJ"],pA=fit["pA"],gain_adult=fit["gain_adult"]))
            env.close()
    write_rows("threshold_checks.csv",records)

if __name__=="__main__":
    main()
