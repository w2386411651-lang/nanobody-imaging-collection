"""Continuous Hill audit. No floats are used to prove feasibility or exclusion."""
from reader import *
from itertools import permutations,product
from math import isqrt
from functools import cache
M=10**55
ONE=F(1);TWO=F(2)
MODES=('rank','file','all')
STYLES={'main':SET[0],'second':SET[1],'free':(None,F('.17'))}
@cache
def power(r,h):
 # h on the dyadic mesh. Child powers are geometric means.
 if h in (1,2):return (r**int(h),)*2
 k=h.denominator
 assert k&(k-1)==0 and 1<h<2
 a,b=power(r,h-F(1,k));c,d=power(r,h+F(1,k))
 def floor(v):return isqrt(v.numerator*M*M//v.denominator)
 return F(floor(a*c),M),F(floor(b*d)+1,M)
def span(r,L,R):
 a,b=power(r,L);c,d=power(r,R)
 return min(a,c),max(b,d)
def clip(lines):
 # a*s+c <= 0 (strict if flag true), s>0. Bounds plus flags of excluded endpoints.
 lo=F(0);hi=None;sl=True;sh=False
 for a,c,strict in lines:
  if a==0:
   if c>0 or c==0 and strict:return
  elif a>0:
   if c>=0:return
   h=-c/a
   if hi is None or h<hi:hi=h;sh=strict
   elif h==hi:sh|=strict
  elif c>=0:
   l=-c/a
   if l>lo:lo=l;sl=strict
   elif l==lo:sl|=strict
  if hi is not None and (lo>hi or (lo==hi and (sl or sh))):return
 return lo,hi,sl,sh
def pareto(lines,lower):
 # For s>0, retain the lines that may define a max (lower) or min (upper).
 out=[];best=None
 for a,c in sorted(set(lines),reverse=lower):
  if best is None or (c>best if lower else c<best):
   out.append((a,c));best=c
 return out
class Model:
 def __init__(self,p,style,mode,override=None,d=None):
  self.H,e=STYLES[style];self.mode=mode
  data=[(F(x),j,tuple(map(F,Y)))for x,j,Y in p['rows']]
  vals=[v for x,j,Y in data for v in Y]
  self.D=max(vals)-min(vals);self.e=e=(e if d is None else d)*self.D
  if self.H:
   assert data[0][0]==0
   self.b=mean(data[0][2])
  else:self.b=F(0)
  self.rows=Q=[(x,j,tuple(v-self.b for v in Y))for x,j,Y in data if x>0]
  self.n=n=len(Q);self.r=[1/x for x,j,Y in Q]
  self.um=min(min(y)+e for x,j,y in Q)
  self.disjoint=[j for x,j,y in Q if max(y)-min(y)>2*e]
  self.edges=[]
  for i,j in product(range(n),repeat=2):
   _,a,y=Q[i];_,b,v=Q[j]
   if self.H:self.edges.append((i,j,max(y)-e,self.H*(min(v)+e)))
   if i==j:continue
   if override is not None:pairs=override(a,b,y,v)
   elif mode=='all':pairs=[(max(y),min(v))]
   elif mode=='file':pairs=zip(y,v)
   else:pairs=zip(sorted(y),sorted(v))
   for l,u in pairs:self.edges.append((i,j,l-e,u+e))
  self.impossible=(self.H and self.um<=0)or any(i<j and l>=u for i,j,l,u in self.edges)
  self.edges=[(i,j,l,u) for i,j,l,u in self.edges if not(i>j and l<=u) and not(self.H and l<=0)]
 def box(self,L,R,inner=False):
  if self.impossible:return
  z=[span(r,L,R)for r in self.r]
  if self.H:
   return clip((l-u,l*z[i][int(inner)]-u*z[j][int(not inner)],False)for i,j,l,u in self.edges)
  # Free b. Each ordered pair gives a line bounding b in terms of s.
  low=[];high=[];memo={}
  for i,j,l,u in self.edges:
   p,q=(i,j)if i<j else(j,i)
   if (p,q)not in memo:
    a,b=span(self.r[q]/self.r[p],L,R)
    memo[p,q]=((1/(z[p][1]*(1-a)),1/(z[p][0]*(1-b))),(a/(1-a),b/(1-b)))
   # i<j gives b >= l+(l-u)*Q, with l<u. i>j gives b <= u+(u-l)*Q, with u<l.
   S,C=memo[p,q];k=int((i<j)!=inner)
   base,delta=(l,l-u)if i<j else(u,u-l)
   (low if i<j else high).append((delta*S[k],base+delta*C[k]))
  A=pareto(low,True);B=pareto(high,False)
  # strict upper constraint b<min(u) kept separately even at a tie
  return clip([(a,c-self.um,True)for a,c in A]+[(a-b,c-d,False)for a,c in A for b,d in B])
def cover(m,L=ONE,R=TWO,task='reject',K=None,depth=0):
 # Return leaf count and greatest depth. Split with no gaps, including both endpoints.
 if depth>42:raise AssertionError((m.mode,task,float(L),float(R),K))
 w=m.box(L,R,task=='accept')
 ok=w is not None if task=='accept'else w is None
 if task=='bound'and w:
  # Need s >= Kmax^-h and s <= Kmin^-h, simultaneously for the entire box
  ok=w[1] is not None and w[0]>=span(1/K[1],L,R)[1] and w[1]<=span(1/K[0],L,R)[0]
 if ok:return (1,depth)
 mid=(L+R)/2
 a,c=cover(m,L,mid,task,K,depth+1);b,d=cover(m,mid,R,task,K,depth+1)
 return a+b,max(c,d)
def audit(panels):
 res={};rows=[];stats=Counter();infinite=[];sensitive=[]
 for k,p in panels.items():
  if k.startswith('C'):continue
  for style,(H,d) in STYLES.items():
   if H and F(p['rows'][0][0])!=0:continue
   rec={};bits=['','','']
   for mode in MODES:
    m=Model(p,style,mode)
    a=m.box(ONE,ONE);b=m.box(TWO,TWO)
    if a or b:proof=None
    else:proof=cover(m)
    rec[mode]=dict(s_at_1=a,s_at_2=b,excluded=proof)
    for i,q in enumerate([a,b,a or b]):bits[i]+=str(int(bool(q)))
    if any(v and v[0]==0 for v in (a,b)):infinite.append([k,style,mode])
   assert bits[2]in ('000','100','110','111')
   stats[style+' '+bits[2]]+=1
   if '110'in bits[:2]or '100'in bits[:2]:sensitive.append([k,style,*bits])
   rec.update(code=bits,rows_outside=m.disjoint,D=m.D,e=m.e,b=m.b if H else None)
   res[k+' '+style]=rec
   rows.append([k,p['kind'],style,*bits,','.join(map(str,m.disjoint))or '-',*(int([k,style,md]in infinite)for md in MODES)])
 print(len(res),stats,len(infinite),sensitive,flush=True)
 assert len(res)==117
 dump('proofs',dict(cases=res,tallies=stats,infinite=infinite,sensitive=sensitive))
 write('audit','group kind setting h1 h2 continuous disjoint_rows unbounded_rank unbounded_file unbounded_all',rows)
if __name__=='__main__':audit(get('panels'))
