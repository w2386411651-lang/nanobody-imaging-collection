"""Squared-error control using arbitrary finite partially ordered training sets."""
from public import *
def partitions(n):
    if n==0:
        yield ()
        return
    for p in partitions(n-1):
        for j in range(len(p)):
            yield p[:j]+(p[j]+[n-1],)+p[j+1:]
        yield p+([n-1],)
def fit(tr,k):
    n=len(tr)
    edges=[(i,j)for i in range(n) for j in range(n) if i!=j and le(tr[i],tr[j],k)]
    vals=[i.y for i in tr];best=math.inf;f=[]
    for part in partitions(n):
        m=[0.]*n
        for block in part:
            z=sum(vals[i] for i in block)/len(block)
            for i in block:m[i]=z
        if any(m[i]>m[j]+1e-8 for i,j in edges):continue
        ss=sum((x-y)**2 for x,y in zip(vals,m))
        if ss<best:best=ss;f=m
    # First-order directional certificate over the tangent cone.
    active=tuple((i,j)for i,j in edges if abs(f[i]-f[j])<1e-8)
    assert abs(sum(f)-sum(vals))<1e-8
    for mask in upper_sets(n,active):
        assert sum(vals[i]-f[i]for i in range(n) if mask>>i&1)<1e-8
    return f,best
if __name__=='__main__':
    out=[]
    for label,tr,te in [('AB',A,B),('BA',B,A)]:
        for k in M:
            f,ss=fit(tr,k)
            v=envelope([i._replace(y=x)for i,x in zip(tr,f)],te,k,100,0)
            out.append([label,k,math.sqrt(ss/len(tr)),st.fmean(h-l for l,h in v),*scores(at(v),[i.y for i in te])])
    save('squared','split method train_rmse avg_width mae worst rmse bias agree disagree ties',out)
    print('Squared-error controls and order cone checks passed.')
