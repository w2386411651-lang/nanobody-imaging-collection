"""Second rational elimination in (T1,T2), plus independent workbook/LP concordance."""
from fractions import Fraction as F
from cohort import dump,get
from functools import lru_cache
import triples,sys
@lru_cache(None)
def single(i,d,h):
 r=triples.points(i,d,h)
 if min(q[2]for q in r)<=0:return None
 l=F(0);u=None
 for x,a,_,_ in r:
  if a<=0:continue
  for y,_,b,_ in r:
   w=a/x-b/y
   if w==0:
    if b<a:return None
   elif w<0:l=max(l,(b-a)/w)
   elif u is None or (b-a)/w<u:u=(b-a)/w
 if u!=None and (u<l or u<=0):return None
 return r,l,u
def pair(i,j,H,d,h):
 A,B=single(i,d,h),single(j,d,h)
 if not A or not B:return None
 X,l,r=A;Y,m,n=B
 a,b=X[0][0],X[-1][0];c,e=Y[0][0],Y[-1][0]
 def cross(P,Q,up):
  for x,L,_,z in P:
   if L<=0:continue
   for y,_,U,v in Q:
    if up:yield H*U*x/(L*y),(H*U/L-1)*x
    else:yield L*y/(H*U*x),(L/(H*U)-1)*y
 low=[(2**h*c/b,0),(0,m),*cross(X,Y,False)]
 high=[(e/(2**h*a),0),*cross(Y,X,True)]
 if n!=None:high.append((0,n))
 for f,u in low:
  for g,v in high:
   if f==g:
    if u>v:return None
   elif f>g:
    R=(v-u)/(f-g)
    if r is None or R<r:r=R
   else:l=max(l,(v-u)/(f-g))
  if r!=None and (r<l or r<=0):return None
 y0=max(f*l+u for f,u in low)
 assert all(y0<=g*l+v for g,v in high)
 J=max(l,a)
 inside=J<=b and (r is None or J<=r)
 if inside:
  for g,v in high:
   if g>0:J=max(J,(c-v)/g)
   elif c>v:inside=False
  inside=inside and J<=b and (r is None or J<=r) and max(f*J+u for f,u in low)<=e
 return l,y0,1/(1+max(l/b,y0/e)),inside
def main():
 triples.src=get('cohort')['series']
 D=get('hill');index={};n=inside=same=0
 for v in D.values():
  i,j=v['pair'];H=F(v['H']);d=F(v['d']);h=v['h']
  q=pair(i,j,H,d,h)
  w=v['solution'];assert bool(q)==bool(w),(v,q)
  assert bool(triples.check((i,j),H,d,h))==v['same']
  if q:
   a,b,C,ok=q
   assert C==F(w['C'])and (a,b)==tuple(map(F,w['T_min']))and ok==v['inside']
   assert (2*C>=1)==v['upper']
   n+=1;inside+=ok;same+=v['same']
  else:assert not any(v[k]for k in ['same','inside','upper'])
  index[frozenset((i,j)),H,h]=v
 assert len(index)==len(D)==472
 print('pairs',len(D),n,inside,same)
 if '--core'in sys.argv:return
 alt=get('alt_hill');keys=set();dif=0
 for u in alt['pairs']:
  if u['sheet']=='Fig 1b':
   a,b=['U'+str('BEHKN'.index(t[0]))for t in (u['first'],u['second'])]
  else:
   a,b=['M'+u['sheet'][-1].upper()+k for k in 'TV']
  key=frozenset((a,b)),F(u['H']),u['h'];keys.add(key)
  v=index[key]
  assert F(v['d'])==F(str(u['d']))
  assert [u[k]for k in ['any','same_K','inside','half']]==[bool(v['solution']),v['same'],v['inside'],v['upper']]
  if u['any']:
   L,R=u['coverage_bracket'];f=float(F(v['solution']['C']))
   dif=max(dif,L-f,f-R)
 assert len(keys)==72 and dif<1e-7
 print('independent',len(keys),dif)
 dump('audit.json',dict(exact=len(D),feasible=n,inside=inside,same=same,LP=alt['summary'],LP_cases=len(keys),max_bracket_distance=dif))
if __name__=='__main__':main()
