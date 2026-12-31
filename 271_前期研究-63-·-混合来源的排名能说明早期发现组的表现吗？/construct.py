"""Produce explicit synthetic witnesses using subsets of triangular numbers."""
from rankmath import *
def make(m,D,reverse=False):
    # append each increasing integer at one end, adding i(i-1)/2 or zero
    seq=range(2,m+1)if not reverse else range(m,1,-1)
    seen=1
    history=[]
    for i in seq:
        history.append((i,seen))
        seen|=seen<<(i*(i-1)//2)
        if (seen>>D)&1:break
    assert (seen>>D)&1,(m,D)
    left=set()
    k=D
    for i,prior in reversed(history):
        if not (prior>>k)&1:
            left.add(i)
            k-=i*(i-1)//2
    assert k==0
    order=[]
    for i in range(1,m+1):
        order.insert(0 if i in left else len(order),i)
    assert synthetic(order)==1-D/A(m)
    return order
def pack(v):return ' '.join(map(str,v))
def invert(v):return [v.index(i)+1 for i in range(1,len(v)+1)]
out=[]
def add(key,name,m,d,tail=False,D=None):
    r=labels[name]
    if D is None:D=limits(m,r)[1]
    assert limits(m,r)[0]<=D<=limits(m,r)[1]
    order=make(m,D,True)if tail else make(d,D)+list(range(d+1,m+1))
    lib=[i for i in order if i<=d]
    added=list(range(d+1,125))
    p=synthetic(order)
    q=synthetic(lib)
    lowall=synthetic(added[::-1]+lib)
    same=synthetic(lib+added)
    opposite=synthetic(added+lib)
    assert q>=low(m,r,d)and lowall>=worstfull(m,r,d)
    assert tail or q==1-D/A(d)
    out.append(dict(case=key,metric=name,m=m,d=d,D=D,pooled=p,subset=q,all_reverse=lowall,
                    all_opposite=opposite,all_same=same,synthetic_y_by_x=pack(invert(order))))
for name,r in labels.items():
    add('base',name,100,64)
    add('redistribute',name,100,64,True)
    add('pure',name,100,100)
    add('center',name,100,100,D=round(A(100)*(1-F(r,100))))
    for col in ('bound_scored','bound_all'):
        first=next(int(h['m'])for h in read('thresholds') if h['metric']==name and float(h[col])>0)
        for m in [first-1,first]:
            D=limits(m,r)[1]
            if 1-D/A(m)==F(2*r-1,200):D-=1
            add(col,name,m,m-36,D=D)
    for d in [int(next(z['min_d_for_subset_positive']for z in read('thresholds')if z['metric']==name and z['m']=='100'))+j for j in (-1,0)]:
        if d>=64:add('composition',name,100,d)
save('witness',out)
for r in out:
    print(r['case'],r['metric'],r['m'],r['d'],*[f'{float(r[j]):+.6f}'for j in ('pooled','subset','all_reverse','all_opposite','all_same')])
# Tied binary levels in first 64, 36 distinct and identically ordered above
tied=[]
for h in range(1,33):
    for overlap in range(h+1):
        x=[1]*h+[0]*(64-h)+list(range(2,38))
        y=[1]*overlap+[0]*(h-overlap)+[1]*(h-overlap)+[0]*(64-2*h+overlap)+list(range(2,38))
        r=coeff(x,y)
        u=coeff(x[:64],y[:64])
        if .815<=r<.825 and u<0:
            tied.append(dict(upper=h,overlap=overlap,largest=64-h,pooled=r,subset=u,
                gamma=sums(x,y)[0]/(4*A(100)),x=pack(x),y=pack(y)))
save('tied_examples',tied)
print('Tied counterexamples',len(tied),tied[0]['pooled'],tied[0]['subset'])
