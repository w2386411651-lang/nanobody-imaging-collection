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

from statistics import stdev,pstdev,median
from math import log,ceil,sqrt
def build():
    o={r['group']:{k:float(v)for k,v in r.items() if k!='group'}for r in read('source/ticks')}
    d={g:[]for g in ('S','L')}
    for r in read('source/chart'):
        g=r['group'];z=o[g]
        scale=40/(z['low']-z['high'])
        m,hi,lo=[z['ymid']+(z['mid']-float(r[k]))*scale for k in ('mid','top','bottom')]
        t=(float(r['x'])-z['x0'])*z['time_span']/(z['xlast']-z['x0'])
        assert int(r['frame'])==1+len(d[g])
        d[g].append((int(r['sec']),m,(hi-lo)/2,lo,hi,scale*z['width']/2,t))
    return d
P=build()
D={g:[(int(r['sec']),[float(r[f's{i}'])for i in range(1,11)],float(r['bg'])if r['bg'] else None)for r in read('source/gil')if r['group']==g]for g in P}
def raw(g,how):
    return [[v-(b if how=='row'else 0)for v in x]for t,x,b in D[g][:len(P[g])]if how!='row' or b!=None]
def normalized(X,k=3,pool=False):
    b=list(map(avg,zip(*X[:k])))
    if pool:b=[avg(b)]*len(b)
    return [[a*100/r for a,r in zip(x,b)]for x in X]
def predicted(x,kind='sample'):
    m=avg(x);s=stdev(x) if kind=='sample'else pstdev(x) if kind=='population'else stdev(x)/sqrt(len(x))
    return m,s,m-s,m+s
def diff(a,b):return [x-y for x,y in zip(a,b)]
if __name__=='__main__':
    write('published','group frame sec mean sd lower upper halfstroke estimated_sec',[[g,i+1,*v]for g,A in P.items()for i,v in enumerate(A)])
    stats=[];data=[]
    for g,R in P.items():
        print(g,'y-asymmetry',max(abs(2*r[1]-r[3]-r[4])/2 for r in R),'time mismatch',max(abs(r[0]-r[6])for r in R))
        for how,k,pool,sd in product(['row','raw'],range(1,6),[False,True],['sample','population','sem']):
            X=normalized(raw(g,how),k,pool)
            vals=[predicted(x,sd)for x in X]
            errs=[diff(y,z[1:5])for y,z in zip(vals,R)]
            if k==3 and not pool and sd=='sample':
                data.extend([g,how,i+1,R[i][0],*y,*e]for i,(y,e)in enumerate(zip(vals,errs)))
            for part,ids in [('common',range(min(len(raw(g,'row')),len(X)))),('all',range(len(X))),('early',range(len(X)//2)),('late',range(len(X)//2,len(X)))]:
                seq=[errs[i]for i in ids]
                m,s,l,h=zip(*seq)
                both=[max(abs(a),abs(c),abs(d))for a,b,c,d in seq]
                q=R[0][5]
                stats.append([g,how,k,int(pool),sd,part,len(m),avg(m),avg(map(abs,m)),max(map(abs,m)),avg(s),avg(map(abs,s)),max(map(abs,s)),max(both),sum(abs(v)<=q for v in m),*[sum(v<=w for v in both)for w in [q,2*q,.5,1,2]]])
    write('transform','group bg base pooled sd_def sample n bias_mean mae_mean max_mean bias_sd mae_sd max_sd max_all mean_half all_half all_one all_p5 all_1 all_2',stats)
    write('standard','group bg frame sec mean sd low high dmean dsd dlow dhigh',data)
