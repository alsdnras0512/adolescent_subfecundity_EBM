"""Regenerate the design counts and independently check all headline comparisons."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
base=root/'base'; new=root/'analysis'; out=root/'selection'
out.mkdir(exist_ok=True)
def flags(df):
    q=df.copy()
    q['age']=(q.pA-q.pJ>1e-6)&(q.gain_age>1e-8)
    q['positive']=q.age&(q.pJ>1e-6)&(q.gain_positiveJ>1e-8)
    q['adult']=(q.pA<1-1e-6)&(q.gain_adult>1e-8)
    q['joint']=q.positive&q.adult&(q.gain_joint>1e-8)
    q['strong']=q.joint&(q.gain_joint>=.1)
    return q
cols=['age','positive','adult','joint','strong']
main=flags(pd.read_csv(base/'factorial.csv'))
t2=main.groupby('r')[cols].sum().sort_index(ascending=False)
assert t2.values.tolist()==[[170,55,21,7,6],[176,55,28,10,8],[184,54,34,13,5],[184,42,36,6,4],[173,26,29,0,0]]
t2.to_csv(out/'table2.csv')
joint=main[main.joint].copy()
joint['baseline']=(joint.r==1)
joint.to_csv(out/'joint_cases.csv',index=False)
assert len(joint)==36 and len(joint.query('r<1'))==29
env=['d','P5','shape','active','presence','s0','delta']
assert len(joint.query('r<1')[env].drop_duplicates())==14
allnew=flags(pd.read_csv(new/'new_scenarios.csv'))
core=allnew.query('dense==0 and encounter==.2')
t3=core.groupby(['s0','delta'])[cols].sum()
assert core.groupby(['s0','delta']).size().eq(288).all()
assert t3.values.tolist()==[[268,79,29,12,7],[0,0,0,0,0],[17,17,0,0,0],[97,91,0,0,0],[0,0,0,0,0]]
t3.to_csv(out/'survival_original_pairs.csv')
balance=flags(pd.read_csv(new/'survival_balance.csv'))
assert len(balance)==7200 and (balance.s0+balance.delta<=1+1e-12).all()
relative=balance[balance.design=='relative'].copy()
relative['relative_gain']=relative.relative_gain.round(6)
table3=relative.groupby('relative_gain')[cols].sum()
assert np.allclose(table3.index.to_numpy(),np.arange(9)/4)
assert relative.groupby('relative_gain').size().eq(288).all()
table3.to_csv(out/'table3.csv')
crossed=balance[balance.design=='absolute']
assert crossed.groupby(['s0','delta']).size().eq(288).all()
crossed.groupby(['s0','delta'])[cols].sum().to_csv(out/'survival_absolute_grid.csv')
# Reoptimize proportional pairs independently. Relative W is the invariant objective.
keys_scale=['d','P5','r','shape','active','meanR','presence']
diag=[]
for test_s,test_d,ref_s,ref_d in ((.24,.40,.30,.50),(.35,.10,.70,.20),(.35,.05,.70,.10),(.425,.025,.85,.05)):
    fit=balance.query("design=='scale' and s0==@test_s and delta==@test_d")
    ref=core.query('s0==@ref_s and delta==@ref_d')
    m=fit.merge(ref,on=keys_scale,validate='one_to_one')
    assert len(m)==288
    err=np.abs(m.W_x/m.s0_x-m.W_y/m.s0_y).max()
    discord=sum(int((m[c+'_x']!=m[c+'_y']).sum()) for c in cols[:4])
    assert err<1e-8 and discord==0,(err,discord,test_s,test_d)
    diag.append(dict(s0=test_s,delta=test_d,reference_s0=ref_s,reference_delta=ref_d,
                     settings=len(m),max_normalized_W_error=err,classification_disagreements=discord))
pd.DataFrame(diag).to_csv(out/'survival_scale_checks.csv',index=False)
benchmark=flags(pd.read_csv(new/'survival_external_benchmark.csv'))
assert len(benchmark)==288 and len(benchmark[keys_scale].drop_duplicates())==288
assert np.allclose(benchmark.s0,.81**2.54) and np.allclose(benchmark.s0+benchmark.delta,.81)
benchmark.groupby(['s0','delta','relative_gain'])[cols].sum().to_csv(out/'survival_external_benchmark.csv')
assert list(core[core.joint].active.unique())==[0.]
assert np.allclose(core.W,core.s0*core.N+core.delta*np.where(core.presence==1,core.C_high,1.)*core.high_births)
metrics=core.assign(survival=core.W/core.N).groupby(['s0','delta']).survival.agg(['min','max'])
metrics.to_csv(out/'population_survival.csv')
keys=env+['r','meanR','encounter']
cross=allnew.query('dense==1').merge(allnew.query('dense==0'),on=keys)
assert len(cross)==80 and np.array_equal(cross.joint_x,cross.joint_y)
shared=core.query('meanR==34 and active!=.25').merge(main,on=env+['r'])
assert len(shared)==96 and (shared.W_x-shared.W_y).abs().max()<1e-12
ss=flags(pd.read_csv(new/'dissolution_slices.csv'));assert len(ss)==1376
assert not ss.query('s0==.7').adult.any()
def bands(g,field):
    x=g.loc[g[field],'P5'].sort_values()
    return [(round(v.min(),2),round(v.max(),2)) for _,v in x.groupby((x.diff()>.011).cumsum())]
assert bands(ss.query("r==1 and shape=='hyper' and presence==1 and s0==.3"),'joint')==[(.54,.70)]
summary=[]
for key,g in ss.groupby(['s0','delta','r','shape','presence']):
    for trait in ['joint','adult']:
        for lo,hi in bands(g,trait):
            summary.append(dict(zip(['s0','delta','r','shape','presence'],key))|dict(trait=trait,grid_min=lo,grid_max=hi))
pd.DataFrame(summary).to_csv(out/'dissolution_intervals.csv',index=False)
m1=pd.read_csv(new/'model1_new.csv')
assert len(m1)==216 and m1.query('s0==.7 and delta==.1').d.agg(['min','max']).tolist()==[5,8]
assert m1.query('s0==.7 and delta==.2').d.agg(['min','max']).tolist()==[16,29]
assert (m1.query('s0==.85').d==0).all()
assert len(pd.read_csv(new/'ceiling.csv'))==24 and len(pd.read_csv(new/'partial_curve.csv'))==60
print(json.dumps(dict(main=len(main),additional_core=len(core),additional_rows=len(allnew),shared_with_original=len(shared),max_W_shared=float((shared.W_x-shared.W_y).abs().max()),dense_repeats=len(cross),dense_max_diff=float((cross.W_x-cross.W_y).abs().max()),p5_rows=len(ss),positive_linked=int(main.query('r<1').positive.sum())),indent=2))

