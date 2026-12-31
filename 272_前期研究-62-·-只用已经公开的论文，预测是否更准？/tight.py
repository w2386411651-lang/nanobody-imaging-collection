from robust import *
def middle(p,a,b):return (1-a)*(1-b)*p[0]+(a+b-2*a*b)*p[1]+a*b*p[2]
def kernel(g):
    def at(s,t):
        if (s,t) not in memo:
            z={k:(middle(v,s,t),)for k,v in g.items()}
            memo[s,t]=best(z,0,min)
        return memo[s,t]
    memo={}
    return at
def tight():
    g=graph('missing')
    at=kernel(g)
    q,r=best(g,2,min)
    p=vals(g,r)
    (opt,x),_=interval(p)
    print('candidate',float(opt),float(x),flush=True)
    result=[]
    def proof(a,b,depth=0):
        assert depth<20
        z=[(a,a),(a,b),(b,b)]
        co=[at(i,j)[0]for i,j in z]
        if min(co)>=opt:mode='bound'
        elif all(h>=middle(p,i,j)for h,(i,j)in zip(co,z)):mode='path'
        else:
            y=(a+b)/2;proof(a,y,depth+1);proof(y,b,depth+1);return
        result.append(dict(left=a,right=b,min0=co[0],min1=co[1],min2=co[2],proof=mode))
    proof(F(0),F(1))
    print('pieces',len(result),flush=True)
    # Upper bound attained by a path selected at u=0, positive over [0,1]?
    top,order=best(g,0,max)
    print('upper path',list(map(float,vals(g,order))),flush=True)
    # Use current violating order to propose the first zero, check all
    # competitors at the immediately smaller grid point.
    R=10**8;hi=R
    assert q<0
    while True:
        lo=0
        while hi-lo>1:
            mid=(lo+hi)//2;s=F(mid,R)
            if middle(p,s,s)>0:lo=mid
            else:hi=mid
        f=F(lo,R);t=F(hi,R)
        v,w=at(f,f)
        if v>0:break
        hi=lo;p=vals(g,w)
    print('first',float(f),float(t),[float(at(i,j)[0])for i,j in [(0,0),(0,f),(f,f),(t,t)]],flush=True)
    assert min(at(i,j)[0]for i,j in [(0,0),(0,f),(f,f)])>0 and at(t,t)[0]<0
    def code(p):return ' '.join(str(6+i) for i in p)
    save('pieces',result)
    save('earliest',[dict(minimum=opt,at_percentage=x*100,path=code(r),
         u_lower=100*f,u_upper=100*t,lower_at_lower=at(f,f)[0],upper_at_upper=at(t,t)[0],first_path=code(at(t,t)[1]),
         adverse_path=code(order),adverse_min=interval(vals(g,order))[0][0])])
if __name__=='__main__':tight()
