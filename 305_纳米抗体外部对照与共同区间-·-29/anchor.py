"""Independent edge-octave theorem and sensitivity to zero allowance. No fitting search."""
from exact import F,O,Z,SET,inputs,readseries,Curve,cuts,cell,polygon
from extract import json,csv,dump,Path,sheet
from itertools import combinations
def side(v,part,d):
 # v rows (x,low,high,mean), positive positions only for shape checks
 a=[r for r in v if r[0]]
 D=max(r[2]for r in v)-min(r[1]for r in v)
 x=[r[0]for r in a];l=[r[1]-D*d for r in a];u=[r[2]+D*d for r in a]
 if any(max(l[:i+1])>u[i]for i in range(len(x))):return None
 lo=max(l[i]for i,t in enumerate(x)if part=='last'or t<=2*x[0])
 hi=min(u[i]for i,t in enumerate(x)if part=='first'or 2*t>=x[-1])
 if lo>hi:return None
 return lo,hi,min(u),D
def target(A,B,H,d,units=None):
 # right edge. A first octave, B last octave
 a=side(A,'first',d);b=side(B,'last',d)
 if not a or not b:return None
 if A[0][0]and B[0][0]:return Z
 assert A[0][0]==B[0][0]==0
 if units==None:units=a[-1],b[-1]
 # solve max of all lower bounds on e.
 e=Z
 for va,vb,(l,u,m,D),(j,k,n,E),p,q in [(A,B,a,b,*units),(B,A,b,a,*reversed(units))]:
  x=va[0][3];y=vb[0][3]
  assert p>0 and q>0
  e=max(e,(x-m)/p,(l-m-H*(k-y))/(H*q),(l-x-H*(k-y))/(p+H*q))
 return e
def allow(A,B,H,d,free=False):
 a=side(A,'first',d);b=side(B,'last',d)
 if not a or not b:return False
 if A[0][0]and B[0][0]:return True
 def heights(k,v):
  l,u,m,D=k;_,a,b,c=v[0]
  low,hi=(a-d*D,b+d*D)if free else(c,c)
  if low>m:return None
  return max(Z,l-min(m,hi)),u-low
 t=heights(a,A);w=heights(b,B)
 return bool(t and w and t[0]<=H*w[1]and w[0]<=H*t[1])
def overlap(x):return [next(t[0]for t in x if t[0]),x[-1][0]]
def sharp(A,B,H,d,units):
 v=[target(A,B,H,d,units),target(B,A,H,d,units[::-1] if units else None)]
 vals=[s for s in v if s!=None]
 return min(vals)if vals else None
def joint(src):
 d=F('.17');H=F('2.5')
 ks=['U4','U1','U2','U3']
 raw=[readseries(src[k],'raw',0)for k in ks]
 C=list(Curve(v,True)for v in raw)
 S=[O,F('1.6'),H,F('2')];rho=F(125)
 assert S[0]==1 and max(S)/min(S)<=H
 assert all(c.D*s<=C[0].D for c,s in zip(C,S))
 peak=C[2].D*(C[2].u[-1]+d)*H
 results=[]
 for w in (Z,O):
  # Scaled, zero-subtracted values. Fixed gains, target & control pairs share values.
  common=F(9)*(1-w);right=common+peak*w
  vals=[[Z,common,common,F(28),F(55),F(90)]]+[[Z,Z,Z,Z,common,right]for i in range(3)]
  fit=[]
  for c,s,v in zip(C,S,vals):
   assert len(v)==len(c.raw)
   y=[t/s+c.base for t in v]
   assert y[0]==c.base
   assert all(l-d*c.D<=z<=u+d*c.D for (x,l,u,m),z in zip(c.raw,y))
   fit.append(list(map(str,y)))
  for i,j in combinations(range(4),2):
   r=rho if not i else O
   pts=list(zip(C[i].x,vals[i]))+[(x/r,y)for x,y in zip(C[j].x,vals[j])]
   assert all(x>t or y<=z for x,y in pts for t,z in pts)
   assert min(C[i].last,C[j].last/r)>=2*max(C[i].first,C[j].first/r)
  results.append(dict(W=str((right-common)/C[0].D),raw_fits=fit,scaled=[list(map(str,v))for v in vals]))
 return dict(names=ks,r=str(rho),overlap=str(C[1].last/rho/C[0].first),scales=list(map(str,S)),peak=str(peak),span=str(C[0].D),examples=results)

def main():
 assert __debug__
 src=json.loads(Path('panels.json').read_bytes())['series']
 R=json.loads(Path('results.json').read_bytes())
 table=sheet('49000','Figure1d')
 se={'P'+str(i):table[c+'5']for i,c in enumerate('DGJMPS')}
 def pct(x,n):return float(n*x)if x!=None else ''
 out={};summary={}
 with open('anchors.csv','w',newline='',encoding='utf-8-sig')as f:
  w=csv.writer(f)
  w.writerow('id group H d anchored feasible_flat free_zero_flat e_percent_of_span multiplier_SEM'.split())
  for k,v in R.items():
   a,b=inputs(src,v)
   if overlap(a)!=overlap(b)or bool(a[0][0])!=bool(b[0][0]):continue
   for i,(H,d)in enumerate(SET):
    t=v['settings'][i]
    zero=not a[0][0];rs=list(map(F,v['rs']))
    u=allow(a,b,H,d);l=allow(b,a,H,d)
    free=allow(a,b,H,d,True)or allow(b,a,H,d,True)
    e=sharp(a,b,H,d,None)
    assert (u or l)==(e==0)==('3'in t['mask'])
    assert u==(t['mask'][-1]=='3') and l==(t['mask'][0]=='3')
    m=rs.index(O);bits=[1 if x=='3'else 0 for x in t['mask']]
    assert bits[m:]==sorted(bits[m:])and bits[:m+1]==sorted(bits[:m+1],reverse=True)
    z=None
    if v['group']=='positive':
     z=sharp(a,b,H,d,[se[v['a']],se[v['b']]])
     assert free==(e!=None and e<=d)
    if not zero:assert free==(l or u)
    g=v['group'];o=summary.setdefault((g,i),[0,0,0])
    o[0]+=1;o[1]+=int(u or l);o[2]+=int(free)
    w.writerow([k,g,float(H),float(d),int(zero),int(u or l),int(free),pct(e,100)if zero else '',pct(z,1)])
    out[k+'_'+str(i)]=dict(right=u,left=l,free=free,e=str(e)if e!=None and zero else None,k=str(z)if z!=None else None)
 j=joint(src)
 assert F(j['examples'][1]['W'])==F(R['target_U4_U2']['settings'][0]['max']['W'])
 print('joint',float(F(j['examples'][1]['W'])),float(F(j['peak'])),len(out))
 print(summary)
 dump('anchor.json',dict(joint=j,edge=out))
if __name__=='__main__':main()
