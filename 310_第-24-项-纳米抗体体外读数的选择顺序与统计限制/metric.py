"""Build rational support and interval witnesses from numerical candidates."""
from geometry import *
def get(key,drop):
 rows=source()[key][int(drop):]
 return ([F(x)for x,_,_ in rows], [sorted(F(q)for q in row)for _,_,row in rows])
def save():
 results={}
 for key in source():
  for drop in [False,True]:
   X,Y=get(key,drop)
   for mode in ('band','pair'):
    p=diagnostics(*table(key,drop),mode)
    r=lambda v:F('%.13g'%v)
    k=r(p['k']);A=r(p['A']);c=F(0)if not drop else r(p['c'])
    w=[F(0)for _ in X];idx=p['ids']
    for i in idx:w[i]=(X[i]+k)**2/math.prod(X[i]-X[j]for j in idx if i!=j)
    d=dict(key=key,drop=drop,mode=mode,ids=idx,k=str(k),A=str(A),base=str(c),
     lo=str(r(p['ratio']-2e-8)),hi=str(r(p['ratio']+2e-8)),w=list(map(str,w)))
    if mode=='pair':
     m=[sum(y)/3 for y in Y]
     b=-sum(t*q for t,q in zip(w,m))
     v=[sum(t*(row[j if t>=0 else 2-j]-a)for row,t,a in zip(Y,w,m))for j in range(3)]
     den=sum(v0*v0 for v0 in v)
     d['z']=[str(b*t/den*F(1000000003,1000000000))for t in v]
    results[key+('_nozero'if drop else '')+'_'+mode]=d
 dump('witness.json',results)
if __name__=='__main__':save()
