"""Dashboard data. All decisions displayed on a 0.1 percentage-point d grid."""
from continuum import *
from collections import Counter
from sharp import K
import math
def main():
 assert __debug__
 curves=dataset('native')
 rows=[]
 for k in K:
  name='A_'+k
  controls,rt,le,solo=prep(name)
  same=[signature(pinned(a),pinned(b),O,True)for key,kind,a,b in pairs(curves[name])if kind=='paired']
  data=[]
  for H in [F(i,10)for i in range(10,41)]+[F(i)for i in (5,6,8,10,20,50,100)]:
   h=1/H
   ctrl=[(loss(sig,h),tag)for sig,tag in controls]
   U=min(max(loss(sig,h)for sig in col)for col in le)
   P=min(max(loss(sig,h)for sig in col)for col in rt)
   N=max(loss(sig,h)for sig in same)
   I=min(loss(sig,h)for sig,r,key in solo)
   def pack(x):return [round(100*float(x),8),math.ceil(1000*x)]
   data.append(dict(H=float(H),C=[[key,*pack(val)]for val,key in ctrl],P=pack(P),N=pack(N),U=pack(U),I=pack(I)))
  rows.append(dict(name=k,samples=data))
 for i in range(len(rows[0]['samples'])):
  samples=[row['samples'][i]for row in rows]
  L=max(v['N'if j<3 else 'P'][1]for j,v in enumerate(samples))
  U=min(v['U'][1]for v in samples[3:])
  if L<U:assert sum(c[2]<U for v in samples for c in v['C'])<=30
  for k0,n in [(3,4),(4,6),(5,5)]:
   v=samples[k0]
   assert sum(c[2]<v['U'][1]for c in v['C'])<=n
  if samples[0]['H'] in (2.0,2.5):
   print(samples[0]['H'],L,U,[sum(c[2]<=t for v in samples for c in v['C'])for t in (170,210)])
 dump('dashboard.json',rows)
if __name__=='__main__':main()
