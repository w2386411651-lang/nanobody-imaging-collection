from width import setup,worst
from bounds import *
from direct import refit

def check(mode):
    p=setup(mode)
    v=data('paired')[1]
    a=sorted(v[:9]+v[10:])
    assert len(a)==14 and (min(a),max(a))==(50,85)
    lo=a[0];hi=a[-1]
    rows=[]
    for n in range(len(a),0,-1):
        ok=0
        for k in range(0,len(a)+1-n):
            L=a[k];U=a[k+n-1];r=(U-L)/2;c=(U+L)/2
            m,i=worst(p,r,c-65)
            x,v,b=data(mode)
            y=point([z+c*t for z,t in zip(v,b)],b,r,i)
            refit(x,y,m)
            ok+=int(m<=0)
            rows.append(dict(mode=mode,n=n,start=k+1,L=display(L),U=display(U),max_delta=display(m),pass_all=int(m<=0)))
        if ok: break
    assert ok
    print('Maximum coverage',n,'of 14.',flush=True)
    cfg=config(mode,(hi+lo)/2);d=(hi-lo)/2
    (v1,i),(v2,h)=extreme(corners(cfg),d)
    seed=point(cfg[1],cfg[2],d,i)
    y,lb,t=minimum(cfg,d,seed)
    assert q(cfg[-1],y)==lb and display(v2)==rows[0]['max_delta']
    refit(cfg[0],y,lb)
    print('Observed range',display(lb),display(v2),flush=True)
    return rows,dict(mode=mode,L=display(lo),U=display(hi),delta_min=display(lb),delta_max=display(v2),interior=t,max_covered=n)

if __name__=='__main__':
    rows,z=check('primary')
    write('coverage.csv',rows)
    write('observed_range.csv',[z])
