from analysis import *
from math import inf
def ratio(point,eps=0,div=9):
    _,m,s,*_=point
    u=div*((s+eps)/(m-eps))**2
    if u>=10/9:return inf
    k=u/(1-0.9*u)
    return 1+k+sqrt(k*(2+k))
def check(g,how,eps=0,div=9):
    x=raw(g,how)
    bounds=[ratio(p,eps,div)for p in P[g][:len(x)]]
    for i,j in combinations(range(10),2):
        hi,a=max((v[i]/v[j]/r,t)for t,(v,r)in enumerate(zip(x,bounds)))
        lo,b=min((v[i]/v[j]*r,t)for t,(v,r)in enumerate(zip(x,bounds)))
        yield hi/lo,i+1,j+1,a+1,b+1,(x[a][i]/x[a][j])/(x[b][i]/x[b][j]),bounds[a]*bounds[b]

def tol(g):
    r=P[g][0][5]
    return [('exact',0),('half',r),('stroke',2*r),('p5',.5),('one',1),('two',2)]
def panel(g,e):
    x=P[g]; hs=10 if g=='S'else 30; cs=24 if g=='S'else 60
    (a,sa),(h,sh),(c,sc)=[[avg(v[j]for v in x[i:i+3])for j in (1,2)]for i in(0,hs,cs)]
    def top(m,s):
        return max(((2*k-10)*m+2*sqrt(.9*k*(10-k))*s)/10 for k in range(11))
    am=a-e-9/sqrt(10)*(sa+e);ap=a+e+9/sqrt(10)*(sa+e)
    hm=abs(h-a)-2*e;hp=abs(h-a)+2*e;cm=abs(c-a)-2*e
    assert min(am,hm,cm)>0
    r=top(cm,sc+sa+2*e)-cm
    htop=top(hp,sh+sa+2*e)
    # orientation chosen so raw C-A mean positive. Normalized sign could change.
    low=max(0,cm/ap-(1/am-1/ap)*r/2)
    return [a,h,c,100*(1-abs((c-a)/(h-a))),100*(1-cm/hp),100*r/hm,am,ap,100*(1-low*am/htop),100*r/hm*ap/am]
def trial(g,h):
    for k in range(1,6):
        d=[]
        for x,(_,m,s,*_) in zip(normalized(raw(g,h),k),P[g]):
            cv=stdev(x)/avg(x)
            d.append(abs(cv*m-s)/(1+cv))
        j=len(d)//2
        yield k,j,max(d[:j]),max(d[j:]),max(d)
if __name__=='__main__':
    s=[];p=[];a=[];b=[];t=[]
    for g in 'SL':
        for label,e in tol(g):b.append([g,label,e,*panel(g,e)])
        for h in ['row','raw']:
            rows=list(trial(g,h));best=min(rows,key=lambda x:x[2])[0]
            t.extend([g,h,*r,int(r[0]==best)]for r in rows)
            for d,(label,e) in product([9,10,90],tol(g)):
                B=list(check(g,h,e,d))
                p.extend([g,h,d,label,*u]for u in B)
                count=sum(v[0]>1+1e-10 for v in B)
                violations=[]
                for r,(x,(_,m,sd,*_))in enumerate(zip(normalized(raw(g,h)),P[g]),1):
                    for j,y in enumerate(x,1):
                        rem=abs(y-m)-e-sqrt(.9*d)*(sd+e)
                        if rem>0:violations.append([g,h,d,label,r,j,y,rem])
                a.extend(violations)
                s.append([g,h,d,label,e,count,len(violations),*max(B)])
    write('pair_tests','group bg div tol score i j from to observed limit',p)
    write('screen','group bg div tol eps violations individual score i j from to observed limit',s)
    write('outside','group bg div tol frame cell value excess',a)
    write('windows','group tol eps A H C G G_cap gap_cap A_min A_max renorm_G_cap renorm_gap_cap',b)
    write('heldout','group bg k train_n train test full chosen',t)

    from external import comp
    old=[]
    for g,s,c in [('S',10,24),('L',30,60)]:
        x=normalized(raw(g,'row'))
        z=[(avg(a)-100,avg(b)-100)for a,b in zip(zip(*x[s:s+3]),zip(*x[c:c+3]))]
        for omit in range(11):
            y=[v for j,v in enumerate(z,1)if j!=omit]
            old.append([g,omit,*comp(y)])
    write('recheck','group omit n H_mean H_sd C_mean C_sd G E gap retraced E_min E_max out2 back2 out5 back5 out10 back10',old)
