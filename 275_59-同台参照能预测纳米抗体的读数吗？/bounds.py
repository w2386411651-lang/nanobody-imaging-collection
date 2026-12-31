"""Conservative reading-error envelopes, not statistical confidence limits."""
from curve import *
def boxdiff(y,a,b,c,d):
    # |y - v| - |y - u|, u in [a,b], v in [c,d]
    if y==-inf:return c-b,d-a
    return max(0.,y-d,c-y)-max(abs(y-a),abs(y-b)),max(abs(y-c),abs(y-d))-max(0.,y-b,a-y)
def rowbound(data,s):
    lo=[];hi=[]
    for i,(a,b,c,d)in enumerate(data):
        sub=data[:i]+data[i+1:]
        m,n,h,k=[median(list(x))for x in zip(*[(z,w,z-s*v,w-s*u)for u,v,z,w in sub])]
        l,r=zip(*(boxdiff(y,m,n,h+s*a,k+s*b)for y in [c,d]))
        lo.append(min(l));hi.append(max(r))
    return mean(lo),mean(hi)
def order(D,s):
    p,q=map(sorted,zip(*[(c-s*b,d-s*a)for a,b,c,d in D]))
    m=len(D)//2;C=p[m],q[m]
    assert len(D)%2 and math.isfinite(p[m-1])
    def spread(L,R):return m*(R-L)/2
    h=max(0.,spread(q[m-1],p[m+1])+max(0.,p[m]-(q[m-1]+p[m+1])/2,(q[m-1]+p[m+1])/2-q[m]))
    k=spread(p[m-1],q[m+1])+max(abs(t-(p[m-1]+q[m+1])/2)for t in C)
    return C,h,k
def bound(D,s):
    (m,n),a,b=order(D,0);(h,k),c,d=order(D,s)
    # For fixed base centre u, lower bound via min over adjusted centre v.
    # Upper bound exchanges the roles. Extremal y at endpoints by monotonicity.
    V={h,k}|{y-s*x for l,r,t,w in D for y in (t,w)for x in(l,r)if h<y-s*x<k}
    U={m,n}|{y for l,r,t,w in D for y in(t,w)if m<y<n}
    def low(u,v):
        return sum(min(boxdiff(y,u,u,v+s*l,v+s*r)[0] for y in(t,w))for l,r,t,w in D)
    def high(u,v):
        return sum(max(boxdiff(y,u,u,v+s*l,v+s*r)[1] for y in(t,w))for l,r,t,w in D)
    g=max(min(low(u,v)for v in V)for u in U|{(m+n)/2})
    j=min(max(high(u,v)for u in U)for v in V|{(h+k)/2})
    z=len(D);l,r=rowbound(D,s)
    return max(l,(g+c-b)/z),min(r,(j+d-a)/z),g/z,j/z,(c-b)/z,(d-a)/z,l,r
def pairs(D):
    q=[]
    for (a,b,c,d),(h,k,m,n) in combinations(D,2):
        x=a-k;y=b-h
        if c==m==-inf:lo,hi=-inf,inf
        else:lo,hi=c-n,d-m
        r=[boxdiff(v,0.,0.,x,y)if v!=inf else(-y,-x)for v in [lo,hi]]
        q.append([min(t[0]for t in r),max(t[1]for t in r)])
    return list(map(mean,zip(*q)))
def bounds():
    out=[];drops=[]
    for j in 'ABCD':
        for mode in ['main','labels']:
            d=samples(j,mode);p=point(d)
            for e in [0,.5,1,2]:
                D=interval(d,e)
                if mode=='main' and e!=.5:
                    for k,i in enumerate(d):
                        drops.append([j,e,i,*map(f,pairs(D[:k]+D[k+1:]))])
                for s in [1,.5,.25]:
                    q=bound(D,s);v=sum(fh(p,s))-sum(fh(p,0))
                    assert q[0]-1e-12<=v<=q[1]+1e-12
                    if not e:assert max(abs(q[i]-v)for i in [0,1,6,7])<1e-12
                    pr=pairs(D) if s==1 else []
                    out.append([j,mode,e,s,sum(t[2]==-inf for t in D),*map(f,[v,*q]),*(list(map(f,pr))or ['',''])])
                    if mode=='main'and s==1:print(*out[-1][:5],*[round(x,6)for x in [v,*q[:4],*pr]])
    write('pair_delete','series px id low high',drops)
    write('bounds','series mode px s zero delta lower upper F_low F_high H_low H_high row_low row_high pair_low pair_high',out)
if __name__=='__main__':bounds()
