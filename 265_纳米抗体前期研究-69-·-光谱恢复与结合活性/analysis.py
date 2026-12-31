"""Anonymous numerical score comparisons. Standard library."""
from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations,permutations
from statistics import fmean as avg
from math import fsum,sqrt
import csv
root=Path(__file__).resolve().parent
def read(name):
    with (root/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def fmt(x):return ('0' if abs(x)<1e-10 else format(x,'.12g')) if isinstance(x,float) else str(x)
def write(name,head,vals):
    with (root/(name+'.csv')).open('w',encoding='utf8',newline='')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head.split())
        for r in vals:
            assert len(head.split())==len(r),r
            w.writerow(map(fmt,r))

from fractions import Fraction as F
from math import lcm,factorial,ceil
from itertools import product
def out(name,rows):
    z=list(rows)
    assert all(list(r)==list(z[0])for r in z)
    write(name,' '.join(z[0]),[r.values()for r in z])

def rows(name):return [{k:(int(v) if v.lstrip('-').isdigit() else v)for k,v in r.items()}for r in read('source/'+name)]
def limits(xs):
    a=list(xs)
    return min(a),max(a)
def interval(r,k,e=0):return r[k+'_lo']-e,r[k+'_hi']+e
def cd(r,mode='common',e=0,d=0):
    x=interval(r,'out',e)
    y=interval(r,'back',e)
    t=118-e,132+e
    if mode=='common':points=[(a,a)for a in t]
    elif mode in ('hot_out','hot_back'):points=[(a,a)for a in interval(r,mode,e)]
    elif mode=='separate':points=product(interval(r,'hot_out',e),interval(r,'hot_back',e))
    else:
        lo,hi=t
        p,q={'free':(-d,d),'up':(0,d),'down':(-d,0)}[mode]
        s=set(t)|{v for z in (p,q)for v in (lo+abs(z),hi-abs(z))if lo<=v<=hi}
        points=[(a,b)for a,b in product(s,s)if p<=b-a<=q]
    return limits(F(100*(b-j),a-i)for (a,b),i,j in product(points,x,y))
def bind(r,kind):
    return limits(F(100*(a-c),a-b)for a,b,c in product(*[interval(r,k)for k in ('y_zero','y_hundred',kind)]))
C={(r['side'],r['cold']):r for r in rows('cd')}
B={r['side']:r for r in rows('binding')}
def case(t,mode='common',e=0,d=0):
    return [cd(C[s,t],mode,e,d)for s in 'LR']
def cert(t):
    l,r=C['L',t],C['R',t]
    a,b,c,k=118-l['back_hi'],118-l['out_lo'],132-r['back_lo'],132-r['out_hi']
    assert 0<a<b and 0<c<k-14
    d=F(a*k-b*c,a+c)
    val=100*a/(b+d)
    assert 0<d<14 and case(t,'free',0,d)[0][0]==case(t,'free',0,d)[1][1]==val
    return d,val
if __name__=='__main__':
    z=[];g=[];w=[]
    for kind in ['mark','wide']:
        l,r=[bind(B[s],kind)for s in 'LR']
        z.append([kind,*map(float,l+r),float(r[0]-l[1])])
    write('binding','window L_min L_max R_min R_max gap_at_least',z)
    for t in (20,30):
        d,val=cert(t)
        w.append([t,d,float(d),val,float(val),118+d,118,132-d,132])
        for mode,e,u in [('common',e,0)for e in range(5)]+[(m,0,0)for m in ('hot_out','hot_back','separate')]+[(m,0,i)for m in ('free','up','down')for i in range(15)]:
            l,r=case(t,mode,e,u)
            g.append([t,mode,e,u,*map(float,l+r),float(l[0]-r[1]),float(l[0]-bind(B['L'],'wide')[1]),float(r[0]-bind(B['R'],'wide')[1])])
    write('signals','cold model expand_px drift_px L_min L_max R_min R_max min_L_minus_R min_L_minus_binding min_R_minus_binding',g)
    write('ties','cold drift_exact drift_px value_exact value L_hot_out L_hot_back R_hot_out R_hot_back',w)
    print('Readout bounds checked',w)
