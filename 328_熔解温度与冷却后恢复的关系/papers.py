"""Source checks independent of database. Letters refer only to table pairs in printed order."""
from read_public import article,txt
from itertools import product,combinations
from statistics import mean,correlation
from pathlib import Path
import json,re
def value(x):
    a,b=x.removesuffix('%').split(' ± ')
    return float(a),None if 'n.d.' in b else float(b)
def collect():
    tab=lambda article_id:[[txt(c) for c in r] for r in article(article_id).find('.//table-wrap').findall('.//tr')]
    a=tab("12510460")
    assert len(a)==9 and 'Thermal Reversibility (%)' in a[0] and a[7][3:5]==['n.d.a','n.d.a']
    v=[]
    for j,t in enumerate(a[1:]):
        i=1 if j%2==0 else 0
        assert t[i]==('Original' if i else 'Optimized')
        if j!=6:v.append([value(t[i+2]),value(t[i+3])])
    b=tab("11891404")
    assert b[1][-1]=='Reversibility' and len(b)==5
    h=[[value(t[1]),value(t[-1])] for t in b[2:]]
    return v,h
def decomp(z):
    x,y=zip(*z)
    mx=[mean(x[i:i+2]) for i in (0,2,4)]
    my=[mean(y[i:i+2]) for i in (0,2,4)]
    xx=[t-mx[i//2] for i,t in enumerate(x)]
    yy=[t-my[i//2] for i,t in enumerate(y)]
    def cross(x,y):return sum((a-mean(x))*(b-mean(y)) for a,b in zip(x,y))
    a=cross(xx,yy);b=2*cross(mx,my);c=cross(x,y)
    assert abs(a+b-c)<1.e-8
    return [a,b,c],[[*mx,*my],xx,yy,list(x),list(y)]
def extrema(v,k):
    ranges=[[t-k*h,t+k*h] if h else [t] for row in v for t,h in row]
    def stats(w):
        x=w[::2];y=w[1::2]
        a=sum((x[j+1]-x[j])*(y[j+1]-y[j])/2 for j in (0,2,4))
        c=sum(i*j for i,j in zip(x,y))-sum(x)*sum(y)/6
        return a,c-a,c
    r=list(product(*ranges))
    assert len(r)==2048
    return [[min(t),max(t)] for t in zip(*(stats(w) for w in r))]
def order(v,k):
    def side(a,b):
        x,h=a;y,g=b
        return 1 if x-y>k*(h+g)+1.e-10 else -1 if y-x>k*(h+g)+1.e-10 else 0
    a=[side(x,u)*side(y,w) for (x,y),(u,w) in combinations(v,2)]
    return [a.count(j) for j in (1,-1,0)]
def main():
    v,h=collect()
    centre=lambda v:[(a,b) for (a,_),(b,_) in v]
    p=centre(v);z=p[:6]
    (a,b,c),(xy,x,y,u,w)=decomp(z)
    lo,hi=0.,1.
    for _ in range(24):
        t=(lo+hi)/2
        if extrema(v[:6],t)[2][1]<0:lo=t
        else:hi=t
    out=dict(cd=v,dsc=h,within_between_total=[a,b,c],correlations=[correlation(x,y),correlation(xy[:3],xy[3:]),correlation(u,w)],
        seventh=correlation(*zip(*p)),removed=[correlation(*zip(*(z[:2*i]+z[2*i+2:]))) for i in range(3)],
        corner_ranges={str(k):extrema(v[:6],k) for k in (.5,1.)},critical=[lo,hi],
        initial=[order(v[:6:2],k) for k in (0,1,2)],second=[order(v[1:6:2],k) for k in (0,1,2)],
        dsc_order=[order(h,k) for k in (0,1,2)])
    Path('controls.json').write_bytes((json.dumps(out,indent=2)+'\n').encode())
    del out['cd'],out['dsc']
    print(out)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    main()
