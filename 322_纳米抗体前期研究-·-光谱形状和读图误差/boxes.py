import numpy as np,json
from pathlib import Path
raw=json.loads((Path(__file__).resolve().parent/'chart_paths.json').read_bytes())
def boxes(lams,dx=.4935,axis='ticks'):
    xaxis=np.array(raw['x']);baseline=raw['y'][4]
    z=[]
    paths=[np.array([(a,b,c,d) for p in raw['cd'][k] for (a,b),(c,d) in zip(p,p[1:])]).T for k in 'NDR']
    for lam in lams:
        x=np.interp(lam,np.arange(200,251,10),xaxis) if axis=='ticks' else xaxis[0]+(lam-200)*(xaxis[-1]-xaxis[0])/50
        triple=[]
        for a,b,c,d in paths:
            ins=(np.minimum(a,c)<=x+dx)&(np.maximum(a,c)>=x-dx)
            aa,bb,cc,dd=[u[ins] for u in [a,b,c,d]]
            assert len(aa)>0
            tv=np.divide(1,cc-aa,out=np.zeros_like(aa),where=aa!=cc)
            lower=np.where(aa==cc,0,np.clip((x-dx-aa)*tv,0,1))
            upper=np.where(aa==cc,1,np.clip((x+dx-aa)*tv,0,1))
            y=np.r_[bb+(dd-bb)*lower,bb+(dd-bb)*upper]
            triple.append([baseline-y.max(),baseline-y.min()])
        z.append(triple)
    return np.array(z)
