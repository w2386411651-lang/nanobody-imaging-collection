"""Repair weak numerical dual witnesses by an exact blend with the endpoint monotonicity constraint."""
from cert import nonnegative,numerator
from paths import read,dump,Path,F,unpack,calc
from refine import coords,table
def mend(a,rows,mode):
 x,l,u=rows;v=a['mix']
 if F(v['lo'])<=0:return 0
 w=list(map(F,v['weights']))
 def attempt(t):
  z=w[:]
  z[-1]+=t
  if mode!='base':z[0]-=t
  if sum(z)<0 or sum(y*r for y,r in zip(z,x))<0 or not nonnegative(numerator(x,z)):return None
  obj=-sum(max(q*b,q*c)for q,b,c in zip(z,l,u))/sum(map(abs,z))
  return z,obj
 if attempt(F(0)):return 0
 lo=F(0);hi=F(1,10**10)
 while not attempt(hi):
  lo=hi;hi*=10
  if hi>10:raise ValueError('no finite repair')
 for _ in range(15):
  mid=(lo+hi)/2
  if attempt(mid):hi=mid
  else:lo=mid
 z,obj=attempt(hi)
 old=F(v['lo']);new=max(F(0),min(obj,old))
 v.update(weights=list(map(str,z))if new else [],lo=str(new))
 if 'single'in a and F(a['single']['lo'])==old:a['single']['lo']=str(new)
 return float(old-new)
def handle(p):
 g,mode=p.stem.split('_');d=read('proof/'+p.stem);data=table(g)
 fixes={}
 for k,t in d.items():
  span=max(F(v)for r in data[k]for v in r[2]if v!=None)-min(F(v)for r in data[k]for v in r[2]if v!=None)
  for s,a in t.items():
   step=mend(a,coords(data[k],unpack(s),mode=='mean'),mode)
   if step:fixes[k+':'+s]=step/float(span)
 if fixes:dump(str(p),d)
 print(p.stem,len(fixes),max(fixes.values(),default=0),flush=True)
 return fixes
if __name__=='__main__':
 files=sorted(Path('proof').glob('*.json'))
 fixes={p.stem:handle(p)for p in files}
 if any(fixes.values()):dump('repairs.json',fixes)
 dump('estimates.json',{p.stem:calc(p.stem)for p in files})
