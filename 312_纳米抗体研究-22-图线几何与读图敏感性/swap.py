"""Post hoc, symmetric single-column replacement. Do not interpret as a new observation."""
from certify import *
m=json.loads(Path('source/masks.json').read_bytes())
r={}
for a,b in ((210,150),(150,210)):
 s=m[f'ben_C_{a}_8'];v=m[f'ben_C_{b}_8']
 assert s['x']==v['x'] and len(s['x'])==311
 variants={}
 def solve(q):
  p=Profile(dict(s,y=q));k,w=p.decide(2)
  if k=='no':w=p.shrink(w)
  if k=='unknown':raise ArithmeticError((a,b,q[-1]))
  return {k:w}
 # Every position is tried. Identical verified certificates are stored once.
 ids=[];cases=[]
 for i in range(311):
  y=s['y'].copy();y[i]=v['y'][i]
  r1=solve(y)
  if r1 not in cases:cases.append(r1)
  ids.append(cases.index(r1))
 print(a,'cases',len(cases),'yes',[i for i,j in enumerate(ids)if 'yes'in cases[j]][:6], 'tot',sum('yes'in cases[j]for j in ids))
 lo=324.25;hi=324.55057803
 def end(z):return solve([*s['y'][:-1],z])
 assert 'no'in end(lo)and 'yes'in end(hi)
 while hi-lo>0.0003:
  c=(lo+hi)/2
  if 'yes'in end(c):hi=c
  else:lo=c
 step=dict(lo=lo,hi=hi,proof=end(lo)['no'],witness=end(hi)['yes'])
 print(a,'boundary',lo,hi,step['proof'])
 r[str(a)]=dict(cases=cases,ids=ids,boundary=step)
dump('swap.json',r)
