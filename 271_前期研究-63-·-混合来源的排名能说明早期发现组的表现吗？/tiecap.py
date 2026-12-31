"""Midrank restriction, finite tie cap, and a cap-45 counterexample."""
from rankmath import *
from collections import Counter
def loss(n,t):return (n//t)*A(t)+A(n%t)
def tie_bound(t,d):
    K=A(100)-A(d)
    U=A(d)-loss(d,t)
    assert U>=A(64)-loss(64,t)>0 and loss(100,t)<2*U
    return K/(K+U)
rows=[]
for t in range(1,46):
    for d in range(64,101):
        cap=tie_bound(t,d)
        rows.append(dict(t=t,d=d,minimum_variation=A(d)-loss(d,t),
            ratio_cap=cap,sign_margin=F(163,200)-cap))
        assert (cap<F(163,200))==(d>64 or t<=44)
save('tie_cap',rows)
def check(x,y):
    z=sorted(zip(x,y),key=lambda q:(q[0],-q[1]))
    b={(i,j):int(z[j][0]>z[i][0])-int(z[j][1]>z[i][1])+int(z[j][1]<z[i][1])
       for i,j in combinations(range(len(z)),2)}
    q=sum(u*u for u in b.values())
    for i,j,k in combinations(range(len(z)),3):
        s=b[i,k]*(b[i,j]+b[j,k])-b[i,j]*b[j,k]
        assert s>=0
        q+=s
    assert 2*q==sum((a-c)**2 for a,c in zip(ranks2(x),ranks2(y)))
def patterns(n):
    for v in product(range(n),repeat=n):
        if len(set(v))==max(v)+1:yield v
audit=[]
for n in (2,3,4):
    p=list(patterns(n))
    for x,y in product(p,p):check(x,y)
    audit.append(dict(n=n,orderings=len(p),pairs=len(p)**2))
save('triple_audit',audit)
# cross-table of low / high by low / intermediate / high
counts=[[31,13,1],[14,2,3]]
assert sum(map(sum,counts))==64
pairs=[(i,j)for i,row in enumerate(counts)for j,k in enumerate(row)for _ in range(k)]
pairs.extend((j,j)for j in range(3,39))
x,y=zip(*pairs)
check(x,y)
assert max(map(max,(Counter(x).values(),Counter(y).values())))==45
assert coeff(x[:64],y[:64])<0 and .815<coeff(x,y)<.825
print('tie 44',float(tie_bound(44,64)), 'loss max',loss(100,44))
print('tie 45',sums(x,y),coeff(x,y),sums(x[:64],y[:64]),coeff(x[:64],y[:64]))
save('limit_example',[dict(x=' '.join(map(str,x)),y=' '.join(map(str,y)),
    pooled=coeff(x,y),subset=coeff(x[:64],y[:64]))])
