"""Bounds in hypothetical single-list evaluations with strict ranks."""
from rankmath import *
grid=[]
cut=[]
for name,r in labels.items():
    for m in range(38,161):
        d=max(2,m-36)
        a,b=limits(m,r)
        assert a<=b
        need=next(j for j in range(2,m+1) if A(j)>b)
        needall=next((j for j in range(d,min(124,m)+1) if 2*A(j)>A(124)+b),None)
        cut.append(dict(metric=name,m=m,min_d=d,D_min=a,D_max=b,min_d_for_subset_positive=need,
            min_d_for_all_positive=needall,bound_scored=low(m,r,d),bound_all=worstfull(m,r,d)))
        for q in range(d,min(124,m)+1):
            grid.append(dict(metric=name,m=m,d=q,clinical=m-q,unscored_discovery=124-q,
               bound_scored=low(m,r,q),bound_all=worstfull(m,r,q)))
    for k in ('bound_scored','bound_all'):
        hit=[t['m']for t in cut if t['metric']==name and t[k]>0]
        assert hit==list(range(hit[0],161))
        print(name,k,'guaranteed from',hit[0])
save('thresholds',cut)
save('bounds',grid)
g=(1-A(64)/A(100))/F(163,200)
t=[]
for j in range(1,101):
    gamma=1-((100//j)*A(j)+A(100%j))/A(100)
    s=1-(1-F(163,200)*gamma)*A(100)/A(64)
    t.append(dict(max_block=j,gamma_lower=gamma,threshold=g,effective_lower=s,positive=int(s>0)))
save('ties',t)
print(t[30],t[31])
