"""Independent linear programs based on tabular readings; does not import bounds.py."""
from pathlib import Path
import csv,json,math
import numpy as np
from scipy.optimize import linprog
from itertools import product
if not __debug__:raise SystemExit('Enable assertions')
raw=list(csv.DictReader(Path("observed.csv").read_text(encoding="utf8").splitlines()))
rows=json.loads(Path('results.json').read_bytes())
assert len(raw)==len(rows)==3
counter=0
def solve(d,y,t,U,objective,expected):
    global counter
    # Vertices of each cell suffice for a linear objective on that cell.
    # Include interior supports and above-reference q as a further check of the numerical solution.
    cap=1 if objective=='both' else 3
    a,b=np.meshgrid(sorted(set([0.,.25,.5,.6,d,U])),sorted(set([0.,.1,.3,.5,y,t,.8,1.,cap])))
    a=a.ravel();b=b.ravel()
    if objective=='signal': c=(b<t)*a/d
    elif objective=='both': c=((a>.5)&(b>t)).astype(float)
    elif objective=='mass': c=((a>.5)&(b<t)).astype(float)
    else:raise ValueError(objective)
    m=np.vstack([np.ones_like(a),a,b])
    v=np.array([1,d,y])
    res=linprog(c,A_eq=m,b_eq=v,method="highs")
    assert res.success and min(res.x)>-1e-8
    assert np.max(np.abs(m@res.x-v))<1e-8
    assert np.max(m.T@res.eqlin.marginals-c)<1e-8
    assert abs(v@res.eqlin.marginals-res.fun)<1e-8
    assert abs(res.fun-expected)<1e-8,(d,y,t,U,objective,res.fun,expected)
    counter+=1
for r,z in zip(raw,rows):
    d,y=int(r['cd_percent'])/100,float(r['ratio_printed'])
    h=.05 if r['table_row']=='1' else .005
    assert z['record']==r and (z['d'],z['y'])==(d,y)
    for j in [1,10,25,40,49,50,54,55,60,63,65,67,70,75,80,85,90,95,99,100]:
        x=z['levels'][j-1];t=j/100
        assert x['t']==t
        for k,p,q,u in [('center',d,y,1.),('rounded',d-.005,y+h,1.),('stressed',d-.005,(y+h)/.9,1.1)]:
            solve(p,q,t,u,'signal',x[k]['signal'])
            solve(p,q,t,u,'mass',x[k]['high_low'])
        limit=x['symmetric_limit']
        if limit>0:assert abs((d-.005)*t*(1-limit)-(1+limit)*(y+h))<1e-12
        else: assert (d-.005)*t<=y+h+1e-12
    for name,t in [('joint_any',0.),('joint_half',.5)]:
        solve(d,y,t,1.,'both',z[name])
        solve(d-.005,y-h,t,1.,'both',z[name+'_round'])
print('PASS',counter,'linear programs with primal feasibility, dual certificates and objective checks.')
