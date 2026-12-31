"""Independent graphical feasibility checks. No curve fitting needed."""
import argparse,hashlib,json
from pathlib import Path
from itertools import combinations
import numpy as np
from panels import originals,ink,ticks,ru,section
from models import LABEL,rect,horizontal,slope_set
from uncertainty import gain_interval,covers

def hull(u,v,q,g=1,zero=False,shape=True,return_path=False):
    # Merge duplicate abscissae, then pool adjacent segments whenever a slope increases.
    x=np.round(np.r_[LABEL,q*LABEL[:7]],13)
    y=np.vstack([u,v*g])
    if zero:
        x=np.r_[0.,x];y=np.vstack([[0.,0.],y])
    s,ids=np.unique(x,return_inverse=True)
    lo=np.full_like(s,-np.inf);hi=np.full_like(s,np.inf)
    np.maximum.at(lo,ids,y[:,0])
    np.minimum.at(hi,ids,y[:,1])
    z=np.maximum.accumulate(lo)
    idx=[]
    for k in range(len(s)):
        while len(idx)>1 and shape:
            a,b=idx[-2:]
            if (z[b]-z[a])*(s[k]-s[b])>=(z[k]-z[b])*(s[b]-s[a]):break
            idx.pop()
        idx.append(k)
    w=np.interp(s,s[idx],z[idx])
    ok=bool(np.all(w<=hi+1e-7))
    if return_path:
        assert ok
        assert min(np.diff(w))>=-1e-8
        assert max(np.diff(np.diff(w)/np.diff(s)))<1e-5
        return w[ids][int(zero):]
    return ok

def affine(u,v):
    # Enumerate intersections of the half-plane boundaries.
    a=np.r_[u[:,1],u[:,0]]
    d=np.r_[v[:,0],v[:,1]]
    ss=[(d[i]-d[j])/(a[i]-a[j]) for i,j in combinations(range(len(a)),2) if a[i]!=a[j]]
    ss=[s for s in ss+[0] if s>=0 and max(v[:,0]-s*u[:,1])<=min(v[:,1]-s*u[:,0])+1e-9]
    return [min(ss),max(ss)] if ss else None

def check(q,im):
    ax=ticks(im);s=section(im,ax,350)
    np.testing.assert_allclose([u['pixel_x'] for u in s],[296.125,948.2125])
    np.testing.assert_allclose(s[0]['center'],[187.46,149.98,130.13,98.70,70.91,47.94,28.15,14.52],atol=.15)
    np.testing.assert_allclose(s[1]['center'],[149.90,130.05,98.64,70.79,47.85,28.10,15.20],atol=.15)
    n=0
    for k,item in q['cases'].items():
        p=int(k)
        u,v=rect(s,ax,p)
        lb,ub=item['concave'][0]
        for x in np.arange(.001,1.001,.001):
            assert hull(u,v,x)==(lb<=x<=ub),(k,x)
            n+=1
        assert hull(u,v,lb) and hull(u,v,ub)
        assert not hull(u,v,lb-.00001) and not hull(u,v,ub+.00001)
        assert hull(u,v,.8,shape=False)
        a=affine(u[:-1],v)
        b=item['vertical']['affine']
        if a is None:assert b is None
        else:np.testing.assert_allclose(a,b)
        for val,r in item['rescale'].items():
            for zero,col in [(True,'zero'),(False,'c')]:
                for g in np.linspace(.7,1.4,71):
                    assert hull(u,v,float(val),g,zero)==covers(r[col],g)
                    n+=1
    print('PASS section, curve and scale checks:',n)
    rows=[r for r in q['trace']['140']['rows'] if not r['clipped']]
    assert len(rows)==80
    assert all(max(r['gap'][:6])<=0 for r in rows)
    assert sum(r['gap'][6]>0 for r in rows)==29
    assert all(r['gap'][6]>0 for r in rows if r['x']>=315)
    for key,data in q['pooled'].items():
        p=int(key)
        for r in data['rows']:
            u,v=[ru(ax[k]['y'],np.array(ink(im,k,r['x']+k*652,140))[:,::-1])+
                 np.array([-p,p])/abs(ax[k]['y'][1]) for k in (0,1)]
            assert hull(u,v,.5)==r['half'] and hull(u,v,.8)==r['h80']
            assert hull(u,v,.5,zero=True)==r['half_origin']
            for val,scale,zero in [(.5,1,True),(.8,1.165,False),(.8,1.165,True)]:
                if p>=4 and (p>=6 or not zero or val==.5):
                    hull(u,v,val,scale,zero,True,True)
            for x in np.arange(.3,.84,.01)+.0001:
                ok=any(a<=x<=b for a,b in r['span'])
                assert hull(u,v,x)==ok,(p,r['x'],x)
                n+=1
    print('PASS pooled feasibility and constructed paths. Total checks:',n)
    for name,m in q['minimum'].items():
        for sgn in (-1,1):
            a,b=rect(s,ax,m+sgn*.00001)
            if name=='fixed80':ok=bool(np.all((.8*a[:-1,1]>=b[:,0])&(.8*a[:-1,0]<=b[:,1])))
            if name=='gain':ok=max(b[:,0]/a[:-1,1])<=min(b[:,1]/a[:-1,0])
            if name=='affine':ok=affine(a[:-1],b) is not None
            if name=='neighbor':continue
            assert ok==(sgn==1)
    print('PASS change thresholds')

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--inputs',type=Path,default=Path('inputs'))
    a.add_argument('--data',type=Path,default=Path('results.json'))
    opt=a.parse_args()
    z=json.loads(opt.data.read_bytes())
    im,sec=originals(opt.inputs)
    check(z,im)
    assert abs(z['sec']['profiles'][1]['height_ratio']-(285-112)/(285-59))<.001
    assert all(.85<r['ratio']<.89 for f in z['sec']['profiles'] for r in f['area'].values())
    print('PASS peak checks')
