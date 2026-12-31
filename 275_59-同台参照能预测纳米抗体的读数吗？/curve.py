"""Piecewise linear absolute prediction loss and pairwise spread."""
from fit import *
from bisect import bisect_right
def parts(z):
    v=sorted(z);n=len(v);m=n//2
    F=sum(v[-m:])-sum(v[:m])
    if n%2:
        l,c,r=v[m-1:m+2]
        H=m*(r-l)/2+abs(c-(l+r)/2)
    else:H=m*(v[m]-v[m-1])
    return F/n,H/n
def fh(p,s):return parts([y-s*x for x,y in p])
def knots(p):
    a=slopes(p);m=len(p)//2;extra=[]
    if len(p)%2:
        for u,v in zip(a,a[1:]):
            (x,y),(h,k),(c,d)=sorted(p,key=lambda t:t[1]-(u+v)*t[0]/2)[m-1:m+2]
            if (x+c-2*h)!=0:
                q=(y+d-2*k)/(x+c-2*h)
                if u<q<v:extra.append(q)
    return sorted(set(a+extra))
def curve(p):
    a=knots(p);r=[fh(p,s)for s in a];b=sum(r[0])
    return (a,[sum(t)-b for t in r],r)
def interp(cur,s):
    x,y,_=cur;k=min(len(x)-2,bisect_right(x,s)-1)
    return y[k]+(s-x[k])*(y[k+1]-y[k])/(x[k+1]-x[k])
def regions(curves):
    # Negative region of every curve, strict up to rounding. Store the boundaries.
    pts={t for x,y,_ in curves for t in x}
    for x,y,_ in curves:
        for a,b,c,d in zip(x,x[1:],y,y[1:]):
            if c*d<0:pts.add(a-c*(b-a)/(d-c))
    z=sorted(pts);out=[]
    for a,b in zip(z,z[1:]):
        if b-a<1e-12:continue
        if all(interp(t,(a+b)/2)< -1e-12 for t in curves):
            if out and abs(out[-1][1]-a)<1e-11 and all(interp(t,a)< -1e-12 for t in curves):out[-1][1]=b
            else:out.append([a,b])
    return out
def spread(p):
    ds=[(x-h,y-k)for (x,y),(h,k)in combinations(p,2)]
    w=sorted((y/x,abs(x))for x,y in ds if x)
    left=sum(t for s,t in w)/2
    for s,t in w:
        left-=t
        if left<=0:break
    clip=lambda s:max(0.,min(1.,s))
    a=lambda s:mean(abs(y-s*x) for x,y in ds)
    b=lambda s:mean((y-s*x)**2 for x,y in ds)
    q=ols(p)[0];rho=st.correlation(*zip(*p))
    rank=ranks(p)
    return [rho,rank,s,clip(s),a(0),a(1),a(clip(s)),q,clip(q),b(0),b(1),b(clip(q)),sum(x*y<0 for x,y in ds),sum(x*y==0 for x,y in ds)]
def ranks(p):
    def r(a):return [sum(v<t for v in a)+.5*sum(v==t for v in a)for t in a]
    return st.correlation(*map(r,zip(*p)))
def study():
    bank={};K=[];S=[];T=[];O=[];B=[]
    for j in 'ABCD':
        for mode in ['main','labels','restore']+(['fig12']if j in 'AB'else []):
            d=samples(j,mode);p=point(d)
            v=spread(p);S.append([j,mode,len(d),*map(f,[st.correlation(*zip(*[z[:2]for z in d.values()])),*v])])
            for i in (['none',*d]if mode in ['main','labels']else ['none']):
                u=[t for k,t in zip(d,p)if k!=i]
                h=curve(u);bank[j,mode,i]=h
                x,y,r=h;k=min(range(len(x)),key=y.__getitem__)
                O.append([j,mode,i,*map(f,[x[k],y[k],y[-1],*r[0],*r[-1]])])
                if i=='none':
                    K.extend([j,mode,*map(f,[s,b,a,c])]for s,b,(a,c)in zip(x,y,r))
                    if mode=='main':print(S[-1],O[-1])
    for mode in ['main','labels']:
        for jc in ['A','B','AB','C','D','CD']:
            for strict in [0,1]:
                J=[(j,i,v)for (j,m,i),v in bank.items()if m==mode and j in jc and (strict or i=='none')]
                a=regions([v for j,i,v in J])
                print(mode,jc,strict,[(round(l,6),round(r,6))for l,r in a])
                T.extend([jc,mode,strict,len(J),f(l),f(r)]for l,r in a or [('nan','nan')])
                if not a:
                    # Minimal short witness: try every singleton and then pairs with nonempty gains.
                    shortlist=[(j,i,v) for j,i,v in J if not regions([v])]
                    if shortlist:
                        for j,i,v in shortlist:B.append([jc,mode,strict,j,i,'',''])
                    else:
                        for (j,i,v),(k,n,w) in combinations(J,2):
                            if not regions([v,w]):
                                B.append([jc,mode,strict,j,i,k,n]);break
    write('curves','series mode slope delta F H',K)
    write('spread','series mode n raw_r log_r rank abs_free abs_s abs0 abs1 abs_min sq_free sq_s sq0 sq1 sq_min opposite ties',S)
    write('better','columns mode every_deletion curves from_s to_s',T)
    write('witnesses','columns mode every_deletion col1 delete1 col2 delete2',B)
    write('best','series mode deletion oracle_s oracle_delta full_delta F0 H0 F1 H1',O)
if __name__=='__main__':study()
