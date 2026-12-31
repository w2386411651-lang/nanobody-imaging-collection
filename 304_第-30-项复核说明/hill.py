"""All arithmetic for Hill fit and coverage is rational, using K**h."""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from collections import defaultdict,Counter
import csv
from cohort import dump,get
Z=F(0);O=F(1)
SET=((F('2.5'),F('.17')),(F(2),F('.21')))
def data(raw,d):
 x=[F(t)for t,j,y in raw]
 y=[[F(t)for t in col]for xx,j,col in raw]
 D=max(map(max,y))-min(map(min,y))
 assert D>0 and x[0]==0 and x[-1]>=2*x[1]
 b=sum(y[0])/len(y[0])
 return [(xx,min(t)-b-D*d,max(t)-b+D*d)for xx,t in zip(x[1:],y[1:])],D,b
def less(v,u):
 return u if v is None else v if u is None else min(v,u)
def capbound(L,R,a,b):
 # a*x <= b. Empty interval is encoded by R < 0 or R<L.
 if a>0:R=less(R,b/a)
 elif a<0:L=max(L,b/a)
 elif b<0:return O,Z
 return L,R
def good(L,R):return R is None or (R>0 and L<=R)
def hardcap(curves,H):
 # Terminal response bound independent of shape.
 U=min(c[-1][2]for c in curves)
 L=max(c[-1][1]for c in curves)
 if U<=0:return Z
 return min(O,H*U/L) if L>0 else O
class Band:
 def __init__(self,L,h):
  self.h=h;self.rows=[(x**h,max(Z,l),u)for x,l,u in L]
  self.a=self.rows[0][0];self.b=self.rows[-1][0]
  self.low=[(l,l/x)for x,l,u in self.rows if l>0]
  self.high=[(u,u/x)for x,l,u in self.rows]
  m,n=Z,None
  for x,l,u in self.rows:
   if u<=0:m,n=O,Z;break
  for l,c in self.low:
   for u,d in self.high:m,n=capbound(m,n,c-d,u-l)
  self.m=m;self.n=n
 def amin(self,t):return max([Z]+[l+c*t for l,c in self.low])
 def amax(self,t):return min(u+c*t for u,c in self.high)
 def project(self,H,same,inside,limit):
  # box [s,Hs] times [a*u, (b/2^h)*u]. T in [m,n].
  m=max(self.m,self.a if inside else Z)
  n=less(self.n,limit*self.b if limit!=None else None)
  if not good(m,n):return None
  a,b=(O,O)if same else (self.a,self.b/(2**self.h))
  lo=[(self.amin(m)/H,Z)]+[(l/H,c*a/H)for l,c in self.low]
  hi=[]if n is None else [(self.amax(n),Z)]
  hi.extend((v,c*b)for v,c in self.high)
  return m/b,None if n is None else n/a,lo,hi,m,n,a,b
 def earliest(self,pr,u,s):
  return max([pr[4],pr[6]*u]+[(s-v)/c for v,c in self.high])
def solve(B,H,same=False,inside=False,limit=None,detail=False):
 if same and max(x.a for x in B)*2**B[0].h>min(x.b for x in B):return None
 parts=[x.project(H,same,inside,limit)for x in B]
 if not all(parts):return None
 l,r=Z,None
 low=[];high=[]
 for p in parts:
  l=max(l,p[0]);r=less(r,p[1])
  low.extend(p[2]);high.extend(p[3])
 if not good(l,r):return None
 for j,w in low:
  for k,v in high:
   l,r=capbound(l,r,w-v,k-j)
   if not good(l,r):return None
 if not detail:return True
 s0=max(t+c*l for t,c in low)
 T0=[x.earliest(p,l,s0)for x,p in zip(B,parts)]
 u=l if l else (r/2 if r!=None else O)
 s=max(t+c*u for t,c in low)
 if not s:s=min(t+c*u for t,c in high)/2
 assert s>0 and u>0 and (r==None or u<=r)
 T=[x.earliest(p,u,s)for x,p in zip(B,parts)]
 A=[max(s,x.amin(t))for x,t in zip(B,T)]
 for t,y,x,p in zip(T,A,B,parts):
  assert 0<t and x.m<=t and (p[5]==None or t<=p[5])
  assert s<=y<=H*s and p[6]*u<=t<=p[7]*u
  assert all(q<=y*v/(t+v)<=z for v,q,z in x.rows)
 assert max(A)<=H*min(A)
 assert max(x.a/t for x,t in zip(B,T))*2**B[0].h<=min(x.b/t for x,t in zip(B,T))
 if same:assert len(set(T))==1
 return dict(u_min=str(l),s_min=str(s0),T_min=list(map(str,T0)),u=str(u),s=str(s),T=list(map(str,T)),amplitude=list(map(str,A)))
def full(B,H):
 w=solve(B,H,detail=True)
 if not w:return None
 q=max(F(t)/x.b for t,x in zip(w['T_min'],B))
 C=O/(O+q)
 a=solve(B,H,limit=q,detail=True)
 if not a:
  assert q==0 and all(F(t)==0 for t in w['T_min'])
  a=w
 a.update(C=str(C),attained=q>0)
 return a
def main():
 assert __debug__
 s=get('cohort');res={};G={};counts=defaultdict(Counter)
 head='group H d h n feasible same upper_half both_inside'.split()
 rows=[];grows=[]
 for H,d in SET:
  D={k:data(v,d)[0]for k,v in s['series'].items()}
  for h in [1,2]:
   table={k:Band(v,h)for k,v in D.items()}
   @lru_cache(None)
   def inquiry(ids,common=False):
    return bool(solve([table[c]for c in ids],H,same=common))
   for g,a,b in s['jobs']:
    ids=(a,b);Q=[table[i]for i in ids]
    p=full(Q,H)
    same=inquiry(ids,True);inside=bool(solve(Q,H,inside=True,limit=O));upper=bool(solve(Q,H,limit=O))
    assert not same or p
    assert (not inside or upper)and upper==bool(p and F(p['C'])>=F(1,2))
    end=hardcap([D[i]for i in ids],H)
    if p:assert F(p['C'])<=end
    lab=f'{g}/{a}/{b}/{H}/{h}'
    res[lab]=dict(group=g,pair=ids,H=str(H),d=str(d),h=h,solution=p,same=same,inside=inside,upper=upper,shape_bound=str(end))
    z=counts[g,H,d,h]
    for k,v in zip(head[4:],[True,bool(p),same,upper,inside]):z[k]+=int(v)
    rows.append([g,a,b,float(H),float(d),h,int(bool(p)),int(same),int(upper),int(inside),float(end),float(F(p['C']))if p else '',int(p['attained'])if p else ''])
   for name,ids in s['groups'].items():
    for same in (False,True):
     obj=solve([table[i]for i in ids],H,same=same,detail=True)
     two=[all(inquiry(c,same)for c in combinations(t,2))for t in combinations(ids,3)]
     triples=[inquiry(t,same)for t in combinations(ids,3)]
     missed=[c for c,v,u in zip(combinations(ids,3),two,triples)if v and not u]
     assert bool(obj)==all(triples)
     key=f'{name}/{H}/{h}/{int(same)}'
     G[key]=dict(name=name,H=str(H),d=str(d),h=h,same=same,ids=ids,solution=obj,three_bad=missed)
     grows.append([name,float(H),float(d),h,int(same),len(ids),len(two),sum(two),sum(triples),len(missed),int(all(two)),int(bool(obj))])
     if missed:print(key,'hidden triples',len(missed))
 print(len(res),len(G))
 dump('hill.json',res);dump('groups.json',G)
 def write(n,h,rows):
  with open(n,'w',newline='',encoding='utf-8-sig')as f:
   wr=csv.writer(f);wr.writerow(h);wr.writerows(rows)
 write('pairs.csv','group first second H d h feasible same_K upper_half both_inside endpoint_bound max_fraction attained'.split(),rows)
 write('groups.csv','name H d h common_K curves triples triples_with_all_pairs simultaneous_triples missed all_pairs global'.split(),grows)
 write('counts.csv',head,([g,float(H),float(d),h,*[z[k]for k in head[4:]]]for (g,H,d,h),z in counts.items()))
if __name__=='__main__':main()
