"""Exact minimum extra independent multiplier for the central q on the 11 selected bands."""
from shape import get,coefficients,save
def solve(source):
 x=coefficients(source)['A7']
 spread=x['g_lo']/x['g_hi']
 s=spread**.25
 assert s>1.05 and s<1.06
 d=[[1 if i==j else float('inf')for j in range(3)]for i in range(3)]
 groups={'a':[],'b':[]}
 for i,q in enumerate([1.,.92,.70/.88]):
  for t,c in [('aL',6.3),('aD',13),('bJ',100),('bU',200),('bE',400)]:
   if i and t in ['bJ','bU']:continue
   name='A'+'037'[i]+t
   lo,hi=get(name,source,220,4)
   groups[t[0]].append(dict(tag=name,k=i,x=c*q,m=lo/s,n=hi*s))
 for z in groups.values():
  z.sort(key=lambda t:t['x'])
  for t in z:
   for u in z:
    if t['x']<=u['x']:
     i,j=t['k'],u['k']
     d[i][j]=min(d[i][j],u['n']/t['m'])
 for k in range(3):
  for i in range(3):
   for j in range(3):d[i][j]=min(d[i][j],d[i][k]*d[k][j])
 assert min(d[i][i]for i in range(3))>1-1e-10
 g=[1,*d[0][1:]]
 for z in groups.values():
  y=0
  for t in z:
   gain=g[t['k']]
   y=max(y,t['m']/gain)
   t.update(f=y,response=gain*y)
   assert t['m']-1e-8<=t['response']<=t['n']+1e-8
 return dict(scale=s,spread=spread,gains=g,points=groups)
def removal(block,drop):
 # Minimum s from all simple cycles among three nominal times, recomputing from unexpanded bands
 from itertools import permutations
 s=block['scale']
 w=[[1 if i==j else float('inf')for j in range(3)]for i in range(3)]
 for z in block['points'].values():
  for a in z:
   for b in z:
    if a['tag'] in drop or b['tag'] in drop or a['x']>b['x']:continue
    i,j=a['k'],b['k']
    w[i][j]=min(w[i][j],(b['n']/s)/(a['m']*s))
 out=1.
 for k in (1,2,3):
  for seq in permutations(range(3),k):
   prod=1
   for i,j in zip(seq,seq[1:]+seq[:1]):prod*=w[i][j]
   out=max(out,prod**(-1/(2*k)))
 return out
def run():
 data={k:solve(k)for k in ['pdf','png']}
 for block in data.values():
  assert abs(removal(block,set())-block['scale'])<1e-9
  block['leave_one_out']={a['tag']:removal(block,{a['tag']})for z in block['points'].values()for a in z}
 return data
if __name__=='__main__':save('gain',run())
