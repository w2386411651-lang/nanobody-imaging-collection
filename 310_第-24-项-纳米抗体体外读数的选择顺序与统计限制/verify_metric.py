"""No numerical search. Check bounds with exact fractions and independently test worst pairings."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product,permutations
from math import sqrt,prod,isqrt
import json,math
def read(f):return json.loads(Path(f).read_bytes())
def bracket(q):
 s=10**15
 lb=isqrt(q.numerator*s*s//q.denominator)
 a,b=F(lb,s),F(lb+1,s)
 assert a*a<=q<b*b
 return a,b
def check(src,v):
 x,l,y=zip(*src[v['key']][int(v['drop']):])
 x=list(map(F,x));y=[sorted(F(t)for t in row)for row in y]
 m=[sum(z)/3 for z in y];se2=[sum((q-b)**2 for q in row)/6 for b,row in zip(m,y)]
 lo,hi,k,a,c=[F(v[f])for f in ['lo','hi','k','A','base']]
 w=list(map(F,v['w']));ix=[i for i,t in enumerate(w)if t]
 assert len(ix)==4 and ix==v['ids'] and k>0 and a>0 and 0<lo<hi<lo+F(1,10**6)
 assert len(w)==len(x)and sum(w)==0 and sum(q*t for q,t in zip(w,x))==1
 for i in ix:assert w[i]*prod(x[i]-x[j]for j in ix if i!=j)==(x[i]+k)**2
 # Numerator after clearing all four denominators is at most cubic.
 # Check polynomial identity at four distinct positive values.
 for t in (1,2,3,4):
  assert sum(w[i]*x[i]/(t+x[i]) for i in ix)*prod(t+x[i]for i in ix)==t*(t-k)**2
 b=-sum(u*v0 for u,v0 in zip(w,m));assert b>0
 f=[c+a*z/(z+k)for z in x];delta=[z-q for z,q in zip(f,m)]
 result=dict(rows=[l[i]for i in ix],lo=float(lo),hi=float(hi))
 if v['mode']=='band':
  assert lo*sum(abs(q)*bracket(z)[1]for q,z in zip(w,se2))<=b
  assert all(t*t<=hi*hi*q for t,q in zip(delta,se2))
 else:
  assert v['mode']=='pair'
  # Recompute worst sample variance by actual enumeration on all nonzero-weight rows.
  norm2=F(0)
  for rows in product(*(set(permutations(y[i]))for i in ix)):
   T=[sum(w[i]*value for i,value in zip(ix,cells))for cells in zip(*rows)]
   assert sum(T)==-3*b
   norm2=max(norm2,sum((t+b)**2 for t in T))
  assert 0<lo*lo*norm2<=6*b*b
  ordered=[sum(sorted(w[i]*q for q in y[i])[j]for i in ix)for j in range(3)]
  assert sum((t+b)**2 for t in ordered)==norm2
  z=list(map(F,v['z']))
  assert len(z)==3 and sum(z)==0 and z==sorted(z) and 6*sum(t*t for t in z)<=hi*hi
  for row,d in zip(y,delta):
   assert sum(t*q for t,q in zip(z,row[::-1]))<=d<=sum(t*q for t,q in zip(z,row))
  result['p_floor_diagnostic']=.5*(1-float(hi)/sqrt(2+float(hi)**2))
 return result
def main():
 assert __debug__
 s=read('source/published.json');d=read('witness.json')
 assert set(d)=={k+t+'_'+m for k in ['G1','G2']for t in ['','_nozero']for m in ['band','pair']}
 out={}
 for k,v in d.items():
  assert k==v['key']+('_nozero'if v['drop']else '')+'_'+v['mode']
  out[k]=check(s,v)
  print(k,out[k])
 Path('metric_audit.json').write_bytes((json.dumps(out,indent=1)+'\n').encode())
if __name__=='__main__':main()
