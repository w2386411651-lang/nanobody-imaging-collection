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

from math import prod,log,exp,inf
def num(s):return F(str(s))
data=defaultdict(list)
axes={(int(r['size']),r['tag']):r for r in read('source/axes')}
for r in read('source/ink'):
    size,tag=int(r['size']),r['tag']
    a=axes[size,tag]
    up,down=[(F(a['zero'])-int(r[k]))/F(a['uy']) for k in ['top','bottom']]
    data[(size,tag,*[int(r[k])for k in ('offset','level','width')])].append((down,up,*(int(r[k])for k in ('green','blue','pink','amber','red'))))
offs=sorted({k[2] for k in data})

from functools import lru_cache
@lru_cache(None)
def hull(d=0,w=4,cut=220,r=2,src=0,method='ink'):
    z={}
    for size in ([1,2] if not src else [src]):
        for g,t,a in product("AB","037","ab"):
            tag=g+t+a
            ls=data[size,tag,d,cut,r]
            if not ls:continue
            def add(k,L):
                if not L:return
                y=F(axes[size,tag]['uy'])
                pad=(F('1.5')+F(w))*size/y
                lo,hi=min(l[0]for l in L),max(l[1]for l in L)
                if method!='ink' and k==tag:lo=max(lo,hi-F(method)*size/y)
                p=max(F(0),lo-pad);q=hi+pad
                if k in z:p,q=min(z[k][0],p),max(z[k][1],q)
                z[k]=(p,q)
            add(tag,ls[:1])

            if d in offs[:9]:
                if tag=='A0b':
                    add('U',[v for v in ls if 21<=(v[0]+v[1])/2<=36])
                    add('J',[v for v in ls if 11<=(v[0]+v[1])/2<=21])
                if a=='a':
                    x,y,z0={'A0':(47,74,96),'A3':(46,73,94),'A7':(44,69,93),'B0':(44,73,98),'B3':(40,66,96),'B7':(31,57,90)}[tag[:2]]
                    add(tag+'L',[v for v in ls if x<=(v[0]+v[1])/2<=y])
                    add(tag+'D',[v for v in ls if y<=(v[0]+v[1])/2<=z0])
                    if tag=='B0a':add('D',[v for v in ls if 73<=(v[0]+v[1])/2<=98])
    return z
keys=['Aa','Ab','Ba','Bb']
def tags(k,t):return k[0]+str(t)+k[1]
def signed(group):
    return 1 if group in ['Ab','Ba']else -1
def ratios(z,t):
    a,b,c,d=[z[tags(k,t)]for k in ['Ab','Ba','Bb','Aa']]
    return a[0]*b[0]/c[1]/d[1],a[1]*b[1]/c[0]/d[0]
M={'A':{0:100,3:92,7:70},'B':{0:100,3:42,7:9}}
C={'A':{0:100,3:100,7:88},'B':{0:100,3:50,7:25}}
def q(g,t,mode='ratio',way=0):
    w=way*F(1,2)if t else 0
    m,c=M[g][t]+w,C[g][t]-w
    return {'ratio':F(m,c),'peak':F(m,100),'conc':F(C[g][t]+w,100),'unit':F(1)}[mode]
def Q(t=3,s=0,mode='ratio',a=0,b=0):
    return {g:q(g,t,mode,x)/q(g,s,mode,-x)for g,x in zip('AB',[a,b])}
def factor(x,y,p):
    if y>=x:return F(1)
    if p is None:return F(0)
    return F(y,x)**p
def win(w=4,off=offs[:9],**kw):return {d:hull(d,w,**kw)for d in off}
