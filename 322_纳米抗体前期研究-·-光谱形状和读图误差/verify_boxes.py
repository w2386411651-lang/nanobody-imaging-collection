"""Exact sign tests with fractions. Only the 2007 chart geometry is needed."""
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
import json
root=Path(__file__).resolve().parent
W=F(987,1000)
D=json.loads((root/'chart_paths.json').read_text(),parse_float=F)
proofs=[
 ((1,1,1),{203:24,220:-41,244:17}),
 ((1,1,-1),{205:-2,228:-8,234:15,237:2,250:-7}),
 ((1,-1,1),{205:23,210:-48,223:35,244:-10}),
 ((1,-1,-1),{208:-13,213:-8,230:5,234:70,243:-54})]
@lru_cache(None)
def exact_window(t,k):
    j=min(4,(t-200)//10)
    x=D['x']
    u=x[j]+(x[j+1]-x[j])*F(t-200-j*10,10)
    v=x[0]+(x[-1]-x[0])*F(t-200,50)
    l,h=min(u,v)-W/2,max(u,v)+W/2
    assert h<F('139.987') or l>F('142.450')
    values=[]
    for p in D['cd'][k]:
        for (a,b),(c,d) in zip(p,p[1:]):
            if min(a,c)>h or max(a,c)<l:continue
            if a==c:values.extend((b,d))
            else:
                for z in (max(l,min(a,c)),min(h,max(a,c))):
                    values.append(b+(d-b)*(z-a)/(c-a))
    return ((D['y'][4]-max(values))/W,(D['y'][4]-min(values))/W)
def verify():
    assert {a for a,b in proofs}=={(1,i,j) for i in [-1,1] for j in [-1,1]}
    for signs,op in proofs:
        assert sum(op.values())==sum(x*w for x,w in op.items())==0
        margins=[]
        for s,k in zip(signs,'NDR'):
            score=sum(min(s*w*z for z in exact_window(t,k)) for t,w in op.items())/sum(map(abs,op.values()))
            assert score>F(57,100)
            margins.append(round(float(score),7))
        print(signs,margins)
    # Data reproduced in the 2021 panel D boxes, units of 1/10 pixel above the zero tick.
    # Signed contrast excludes positive proportionality after affine adjustment.
    h=[51,387,-2537,2099];x=[203,232,243,246]
    assert sum(h)==sum(a*b for a,b in zip(h,x))==0
    blue=[(1027,1107),(-43,-13),(-23,-13),(-23,-13)]
    cyan=[(617,657),(-33,-23),(7,17),(-23,-13)]
    for s,box in [(1,blue),(-1,cyan)]:
        bound=F(sum(min(s*w*a,s*w*b) for w,(a,b) in zip(h,box)),10*sum(map(abs,h)))
        assert bound==F(1022,2537)
    print('D, positive gains, additional pixels >=',bound,float(bound))
if __name__=='__main__':verify()
