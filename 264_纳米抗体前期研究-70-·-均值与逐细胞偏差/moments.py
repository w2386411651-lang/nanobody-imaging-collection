from cells import *
from math import isclose
from statistics import stdev
def moment(x,eps=0):
    n=len(x);m=float(sum(x)/n)
    sd=stdev(x)
    z=max(0,abs(m)-eps);M=abs(m)+eps
    lo=max(n*z,sqrt(max(0,2*(n-1)*max(0,sd-eps)**2-n*(n-2)*M*M)))
    hi,k=max(((2*i-n)*M+2*sqrt((n-1)*i*(n-i)/n)*(sd+eps),i)for i in range((n+1)//2,n+1))
    if eps:return lo,hi
    s=1 if m>=0 else -1
    def trial(i):
        up=sd*sqrt((n-1)*(n-i)/(i*n))
        down=up*i/(n-i)
        return [s*(abs(m)+up)]*i+[s*(abs(m)-down)]*(n-i)
    a=trial(1) if isclose(lo,n*abs(m),abs_tol=1e-9)else [(n*m+lo)/2,(n*m-lo)/2]+[0.0]*(n-2)
    b=trial(k if k<n else 1)
    for limit,wit in [(lo,a),(hi,b)]:
        assert isclose(sum(wit),n*m,abs_tol=1e-8)and isclose(stdev(wit),sd,abs_tol=1e-8)and isclose(sum(map(abs,wit)),limit,abs_tol=1e-8)
    return lo,hi,m,sd,a,b
def bounds(u,w):return 100*(1-w[1]/u[0]),100*(1-w[0]/u[1])
def rcost(z):
    # Assignment conditional on both observed, normalized distributions
    u,v,w,t=combine(z)
    h=sorted(p[1]for p in z);c=sorted(p[2]for p in z)
    same=combine([(100,x,y)for x,y in zip(h,c)])[3]
    rev=combine([(100,x,y)for x,y in zip(h,reversed(c))])[3]
    best={0:(0,0)}
    for i,x in enumerate(h):
        f={}
        for mask,(a,b)in best.items():
            for j,y in enumerate(c):
                if mask&(1<<j):continue
                m=mask|(1<<j);p=lengths((100,x,y))[3]
                if m not in f:f[m]=a+p,b+p
                else:f[m]=min(f[m][0],a+p),max(f[m][1],b+p)
        best=f
    assert best[2**len(h)-1]==(same,rev)
    return S(same/u),S(rev/u)
if __name__=='__main__':
    output=[];witness=[];rounds=[]
    for g in 'LS':
        star=list(zip(window(g,0,1,True),window(g,win[g][1],3,True),window(g,win[g][2],3,True)))
        for d,m in list(stages(g))+[('first',star)]:
            z=base(m)
            h=[p[1]-100 for p in z];c=[p[2]-100 for p in z]
            U=moment(h);W=moment(c)
            low,high=bounds(U,W)
            data=stats(z)
            assert low-1e-6<=data[8]<=high+1e-6
            gap=data[11]-high
            m0=min(min(val)for p in (U,W)for val in p[4:])+100
            output.append([g,d,len(z),100+U[2],U[3],100+W[2],W[3],*U[:2],*W[:2],low,high,data[8],data[11],gap,m0,data[7],*rcost(z)])
            if d=='main':
                for name,r in [('H',U),('C',W)]:
                    for kind,w in [('low',r[4]),('high',r[5])]:
                        witness.extend([g,name,kind,j+1,k+100]for j,k in enumerate(w))
                for step in (0.01,.1,1):
                    L,R=bounds(moment(h,step/2),moment(c,step/2))
                    a,b=abs(U[2]),abs(W[2])
                    scoreLo=100*(1-(b+step/2)/(a-step/2))
                    scoreHi=100*(1-max(0,b-step/2)/(a+step/2))
                    rounds.append([g,step,L,R,scoreLo,scoreHi,scoreLo-R])
    write('moments','group test n H_mean H_sd C_mean C_sd Ulo Uhi Wlo Whi net_min net_max net_obs net_avg avg_minus_upper min_witness R_obs R_lo R_hi',output)
    write('trials','group stage end id percent',witness)
    write('rounding','group step net_out_lo net_out_hi avg_lo avg_hi distance',rounds)
    print('Moment constraints and assignments checked',len(output))
