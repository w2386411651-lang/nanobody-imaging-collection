"""Aggregate-only retrospective analysis of publications."""
import csv,math,statistics as st
from math import sqrt,fsum
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations
from fractions import Fraction as F
from statistics import mean,median
from dataclasses import dataclass
def read(path):return list(csv.DictReader(Path(path+'.csv').read_text(encoding='utf-8-sig').splitlines()))
def f(t):
    if t is None:return ''
    return format(float(t),'.11g')if abs(t)>1e-12 else '0'
def write(name,fields,rows):
    with open(name+'.csv','w',encoding='utf8',newline='')as fp:
        w=csv.writer(fp,lineterminator='\n');w.writerow(fields.split())
        for row in rows:
            assert len(row)==len(fields.split()),row
            w.writerow([f(a)if isinstance(a,(float,F))else a for a in row])
@dataclass(frozen=True)
class Paper:
    n:int
    x:F
    y:F
    xx:F
    xy:F
    yy:F
def paper(row):
    n=int(row[0])
    return Paper(n,*[F(int(z),n*(100 if k<2 else 10000))for k,z in enumerate(row[1:])])
def use(r):return paper([r[k]for k in 'n X Y XX XY YY'.split()])
data=defaultdict(dict)
for r in read('source/moments'):data[r['mode']][r['id']]=use(r)
D=data['main']
Ext={'D':data['D']['P27'],**{r['id']:use(r)for r in read('source/external')}}
miss={r['id']:(int(r['n_missing']),F(r['sum_X100'])/100)for r in read('source/missing')}
missxx={r['id']:F(r['sum_XX10000'])/10000 for r in read('source/missing')}
def clusters(th=1,field='shared_ids'):
    g={k:k for k in D}
    for r in read('source/overlap'):
        if int(r[field])>=th:
            a,b=sorted([g[r['a']],g[r['b']]])
            g={i:a if v==b else v for i,v in g.items()}
    return g
G=clusters()
def wavg(t,w):return sum(u*v for u,v in zip(t,w))/sum(w)
def decomp(z,weighted=False):
    a=list(z.values())
    w=[u.n if weighted else 1 for u in a]
    av=lambda fn:wavg([fn(t)for t in a],w)
    x=av(lambda t:t.x);y=av(lambda t:t.y)
    b=av(lambda t:t.x*t.x)-x*x,av(lambda t:t.x*t.y)-x*y,av(lambda t:t.y*t.y)-y*y
    t=av(lambda q:q.xx)-x*x,av(lambda q:q.xy)-x*y,av(lambda q:q.yy)-y*y
    return x,y,b,[v-u for v,u in zip(t,b)],t
def cor(b):return float(b[1])/sqrt(float(b[0]*b[2]))if b[0]*b[2]>0 else None
def rank(t):return [sum(x<y for x in t)+sum(x==y for x in t)/2 for y in t]
def spearman(z):return st.correlation(*[rank([getattr(p,key) for p in z.values()])for key in ('x','y')])
def variants():
    return dict(main=D,complete={i:q for i,q in D.items()if i not in miss},
        two={i:q for i,q in D.items()if q.n>=2},three={i:q for i,q in D.items()if q.n>=3},within=data['within'],across=data['across'],addD=D|data['D'],uniqueV=D|data['uniqueV'],allV=D|data['allV'],both=D|data['D']|data['uniqueV'])
def without(z,k):return {i:r for i,r in z.items()if i!=k}
def iso(z,x):
    pool=defaultdict(list)
    for p in z.values():pool[p.x].append(p.y)
    a=[]
    for k in sorted(pool):
        a.append(([k],pool[k]))
        while len(a)>1 and mean(a[-1][1])<mean(a[-2][1]):
            h,v=a.pop();a[-1][0].extend(h);a[-1][1].extend(v)
    pairs=[(k,mean(v))for h,v in a for k in h]
    if x<=pairs[0][0]:return pairs[0][1]
    for (a,b),(c,d)in zip(pairs,pairs[1:]):
        if x<=c:return b+(x-a)*(d-b)/(c-a)
    return pairs[-1][1]
def predict(z,x):
    if not z:return {}
    u,v,b,h,t=decomp(z);r,s,c,g,l=decomp(z,True)
    def at(a,m,o):return m+(x-a)*o[1]/o[0] if o[0] else m
    p=at(u,v,b)
    return dict(base=v,between=p,clip=min(F(100),max(F(0),p)),median=median(q.y for q in z.values()),isotonic=iso(z,x),byN=at(r,s,c),row=at(r,s,l),balanced=at(u,v,t),row_base=s)
def cv(z,group=None):
    if not group:group={k:k for k in z}
    rr=defaultdict(dict)
    for i,t in z.items():
        a={k:v for k,v in z.items()if group[i]!=group[k]}
        for m,p in predict(a,t.x).items():rr[m][i]=p
    return rr
def score(z,est,base):
    a=[abs(p-z[i].y)for i,p in est.items()];b=[abs(base[i]-z[i].y)for i in est]
    mse=mean(t*t for t in a);bl=mean(t*t for t in b)
    return [len(a),mse,sqrt(mse),mean(a),mse-bl,1-mse/bl if bl else None,mean(a)-mean(b),sum(x<y for x,y in zip(a,b)),sum(x==y for x,y in zip(a,b)),max(a)]
def risk(z):
    a=cv(z)
    return score(z,a['between'],a['base'])[4]
