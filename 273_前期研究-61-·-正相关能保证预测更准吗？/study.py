from bounds import *
from direct import refit
def small():
    # Exact one-coordinate scan with an independent 3-point interpolation
    x,v,a,u,lam,K,Q=config('partial',50)
    z=[q(Q,point(v,a,h,1)) for h in (-1,0,1)]
    A=(z[0]+z[2])/2-z[1];B=(z[2]-z[0])/2
    assert A>0 and -B/(2*A)<-50
    r=extreme(corners(config('partial',50)),50)
    assert [i[0]for i in r]==[A*t*t+B*t+z[1]for t in (-50,50)]
    # Exhaustive signs in a 3D restriction
    x,v,a,u,lam,K,Q=config('primary',65)
    a=[s if i in (9,15,22) else F(0) for i,s in enumerate(a)]
    cfg=(x,v,a,u,lam,K,Q)
    z=[q(Q,point(v,a,5,i)) for i in range(8)]
    assert list(map(lambda w:w[0],extreme(corners(cfg),5)))==[min(z),max(z)]
    assert certify(cfg,5,point(v,a,5,z.index(min(z))))==min(z)
    print('One-dimensional interpolation and eight-corner reference passed.',flush=True)

def threshold(pol,cfg):
    # Nested intervals. A cut from the currently worst endpoint gives an
    # upper bound on first crossing. Stop when all corners pass on the left.
    A,B,C,den=pol;R=10**8
    def one(i,n): return A*R*R+B[i]*n*R+C[i]*n*n
    hi=35*R;value,i=extreme(pol,F(35),False)
    assert A<0 and value>0
    while True:
        lo=0
        while hi-lo>1:
            mid=(hi+lo)//2
            if one(i,mid)>=0: hi=mid
            else: lo=mid
        v,i=extreme(pol,F(lo,R),False)
        if v<0: break
        hi=lo
    w,k=extreme(pol,F(hi,R),False)
    assert v<0<w
    x,b,a=cfg[:3]
    refit(x,point(b,a,F(lo,R),i),v)
    refit(x,point(b,a,F(hi,R),k),w)
    return dict(d_low=f'{lo/R:.8f}',d_high=f'{hi/R:.8f}',max_at_low=f'{float(v):.14f}',max_at_high=f'{float(w):.14f}')

def scan():
    rows=[];radii=[]
    for mode in ['paired','partial','primary','raw','two','drop30']:
        for c,ds in [(65,[0,1,2,3,5,7,8,10,15,20,25,30,35]),(50,[50]),(60,[60])]:
            if mode=='paired' and c!=65: continue
            cfg=config(mode,c)
            x,v,a,u,lam,K,Q=cfg
            pol=corners(cfg)
            J=len(v);M=sum(bool(s) for s in a)
            S=dot(u,u);T=dot(u,v);H=dot(list(map(abs,u)),a)
            if c==65 and mode not in ('paired','partial'):
                r=dict(mode=mode,dim=M,**threshold(pol,cfg),d_slope=display(T/H))
                radii.append(r);print(r,flush=True)
            if mode=='primary' and c==65:ds=list(range(36))
            if mode=='paired':ds=[0]
            for d in ds:
                (lo,m),(hi,h)=extreme(pol,d)
                low=point(v,a,d,m);high=point(v,a,d,h)
                assert q(Q,low)==lo and q(Q,high)==hi
                best,bound,interior=minimum(cfg,d,low)
                lo=q(Q,best)
                assert lo==bound,(mode,c,d,float(lo-bound))
                ma,mb=refit(x,best,lo);wa,wb=refit(x,high,hi)
                rows.append(dict(mode=mode,papers=J,dim=M,center=c,radius=d,L=c-d,U=c+d,
                    slope_min=display((T-H*d)/S),slope_max=display((T+H*d)/S),
                    delta_min=display(lo),delta_max=display(hi),rmse0_at_min=ma,rmse1_at_min=mb,rmse0_at_max=wa,rmse1_at_max=wb,interior=interior,gap='0',vertices=len(pol[1]) if d else 1))
            del pol
    write('limits.csv',rows);write('thresholds.csv',radii)
    print(len(rows),'global intervals certified.',flush=True)

if __name__=='__main__':
    small()
    scan()
