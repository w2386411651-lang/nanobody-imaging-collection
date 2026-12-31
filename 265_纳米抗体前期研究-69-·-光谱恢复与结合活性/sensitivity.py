from composition import *
def corner(e):
    arrays=[]
    for s in 'AHC':
        arrays.append([tuple(k+d for k,d in zip(vals(s),u))for u in product((-e,e),repeat=5)])
    lo,hi=F(1),F(0);count=ok=same=both=0
    for a1,h1,c1 in product(*arrays):
        p,q,r=sum(a1),sum(h1),sum(c1)
        U0=D=T=0
        f=m=n=True
        for x,y,z in zip(a1,h1,c1):
            i,j,k=x*q*r,y*p*r,z*p*q
            U0+=max(0,i-j)
            D+=max(0,min(i,k)-j)
            T+=max(0,j-max(i,k))
            f=f and abs(i-j)<=min(i,k)
            m=m and j>=max(j-i,0)+max(j-k,0)
            n=n and (k-i)*(k-j)<=0
        count+=1;ok+=f;same+=m;both+=n
        R=F(min(D,T),U0)
        lo=min(lo,R);hi=max(hi,R)
    return [e,count,both,same,ok,float(100*lo),float(100*hi)]
def box(s,i,e):
    return limits(F(vals(s)[i]+z+d,sum(vals(s))+5*z-3*d)for d,z in product((-e,e),(-1,1)))
if __name__=='__main__':
    write('corners','pixels n between least_zero full_zero low_max_pct high_max_pct',[corner(e)for e in (2,4)])
    proof=[]
    for e in (2,4):
        for i in K:
            (p,P),(q,Q),(r,R)=[box(s,i,e)for s in 'AHC']
            diff=max(P-q,Q-p)
            margin=min(p,r)-diff
            proof.append([e,i+1,*map(lambda v:float(100*v),[p,P,q,Q,r,R,diff,margin]),margin])
    write('boxes','pixels category A_lo A_hi H_lo H_hi C_lo C_hi max_abs_AH spare_pp spare_exact',proof)
    print('Corner and continuous box checks complete')
