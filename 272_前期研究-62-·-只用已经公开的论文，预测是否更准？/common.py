"""Offline statistical comparisons of anonymous publication means."""
import csv
from dataclasses import dataclass,replace
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,product,permutations,groupby
from math import sqrt,comb,factorial,lcm,fsum
from statistics import median

def read(f):
    with open(f+'.csv',encoding='utf-8-sig',newline='')as fp:return list(csv.DictReader(fp))
def fmt(x):return f'{float(x):.10f}'
def avg(xs):
    v=list(xs)
    return sum(v,F(0))/len(v)
def save(f,rows):
    with open(f+'.csv','w',encoding='utf8',newline='')as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:w.writerow({k:fmt(v) if isinstance(v,(F,float))else v for k,v in r.items()})
@dataclass(frozen=True)
class Paper:
    id:str
    n:int
    x:F
    y:F
    first:str
    indexed:str
    issue:str
    @property
    def year(self):return self.first[:4]

def load():
    v={}
    for r in read('source/articles'):
        n=int(r['n']);k=r['id']
        v[k]=Paper(k,n,F(int(r['X100']),100*n),F(int(r['Y100']),100*n),r['first'],r['indexed'],r['issue_year'])
    return v
ALL=load()
MAIN=sorted([p for p in ALL.values()if len(p.id)==3 and p.id!='P27'],key=lambda p:p.first)
PLUS=[ALL[i] for i in ('P27','L','W','P')]
LINK={frozenset([r['a'],r['b']]):(int(r['shared_ids']),int(r['shared_names'])) for r in read('source/cross')}
def fit(T):
    m=avg(t.x for t in T);v=avg(t.y for t in T)
    b=sum((t.x-m)*(t.y-v) for t in T)/sum((t.x-m)**2 for t in T)
    return m,v,b

@dataclass
class Fold:
    p:Paper
    train:list
    base:F
    line:F
    @property
    def e(self):return self.p.y-self.base
    @property
    def h(self):return self.line-self.base
    @property
    def diff(self):return (self.e-self.h)**2-self.e**2
    @property
    def inside(self):return min(t.x for t in self.train)<=self.p.x<=max(t.x for t in self.train)
    def detail(self):
        return dict(id=self.p.id,first=self.p.first,ntrain=len(self.train),inside=int(self.inside),
                    error0=self.e,error1=self.e-self.h,delta=self.diff)

def fold(p,T):
    T=sorted(T,key=lambda t:t.first)
    m,v,b=fit(T)
    return Fold(p,T,v,v+b*(p.x-m))
def past(p,T,order='first'):
    return [t for t in T if getattr(t,order)<getattr(p,order)]
def roll(X=MAIN,k=5,order='first',overlap=None,targets=None):
    z=[]
    for p in sorted(X,key=lambda t:getattr(t,order)):
        if targets is not None and p.id not in targets:continue
        T=past(p,X,order)
        if overlap is not None:T=[t for t in T if LINK[frozenset([p.id,t.id])][overlap]==0]
        if len(T)>=k and len({t.x for t in T})>=2:z.append(fold(p,T))
    return z
def loo(X=MAIN,targets=None):
    return [fold(p,[t for t in X if t!=p]) for p in X if targets is None or p.id in targets]
def metrics(z):
    return avg(a.e**2 for a in z),avg(a.h**2 for a in z),avg(a.h*a.e for a in z)
def summary(tag,z):
    base,A,B=metrics(z);delta=A-2*B
    assert delta==avg(t.diff for t in z) and A>0
    opt=min(1,max(0,B/A))
    return dict(test=tag,n=len(z),inside=sum(a.inside for a in z),rmse0=sqrt(base),rmse1=sqrt(base+delta),
      mae0=avg(abs(a.e)for a in z),mae1=avg(abs(a.e-a.h)for a in z),wins=sum(a.diff<0 for a in z),
      ties=sum(a.diff==0 for a in z),delta=delta,half=A/4-B,A=A,B=B,root=2*B/A,oracle=opt,oracle_delta=A*opt**2-2*B*opt)
