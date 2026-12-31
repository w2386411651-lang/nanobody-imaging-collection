"""Minimum number of entire x rows that must be left unconstrained for exact fit."""
from panels import *
from itertools import combinations
def majorant(x,l):
 return [max([l[j]for j in range(i+1)]+[((x[k]-t)*l[j]+(t-x[j])*l[k])/(x[k]-x[j])
              for j in range(i)for k in range(i+1,len(x))])for i,t in enumerate(x)]

def blockers(x,l,u):
 scan=Scan(x);single=Scan([F(0)])
 out={}
 for i,j in combinations(range(len(x)),2):
  if l[i]>u[j]:out[i,j]='increasing'
 for i,j,k in combinations(range(len(x)),3):
  if (x[k]-x[j])*l[i]+(x[j]-x[i])*l[k]>(x[k]-x[i])*u[j]:out[i,j,k]='concave'
  if x[i] and (x[k]-x[i])*x[j]*l[j]>(x[k]-x[j])*x[i]*u[i]+(x[j]-x[i])*x[k]*u[k]:out[i,j,k]='reciprocal'
 for q in scan.quads:
  single.quads=[q]
  if interval(single,l,u)[1]:out[q[0]]='four'
 return out

def fits(x,l,u,ix):
 for k in list(map(F,[1,2,4,5,8,10,16,20,32,64,100,128,256,512,1024]))+[F(str(round(10**(j/80),7)))for j in range(-240,400)]:
  z=[v/(v+k)for v in x]
  lo=max([F(0)]+[(l[j]-u[i])/(z[j]-z[i])for i,j in combinations(ix,2)])
  hi=min([(u[j]-l[i])/(z[j]-z[i])for i,j in combinations(ix,2)]+[F(10000)])
  if hi<lo:continue
  b=(lo+hi)/2
  bottom=max(l[i]-b*z[i]for i in ix);top=min(u[i]-b*z[i]for i in ix)
  assert bottom<=top
  a=(top+bottom)/2
  assert all(l[i]<=a+b*z[i]<=u[i]for i in ix)
  return list(map(str,[a,b,k]))

def explore(r):
 x=[F(v)for v,_,s in r];l=[min(map(F,s))for _,_,s in r];u=[max(map(F,s))for _,_,s in r]
 h=majorant(x,l)
 blocks=blockers(x,l,u);ids=range(len(x))
 assert all(v<=z for v,z in zip(h,u))==all(t in ['four','reciprocal']for t in blocks.values())
 for j in range(0,len(x)):
  ok=[c for c in combinations(ids,j)if all(set(c)&set(q)for q in blocks)]
  if ok:break
 certs={tuple(c):fits(x,l,u,[i for i in ids if i not in c])for c in ok}
 return blocks,h,certs
def single_bound(x,l,u,ix):
 lo=(F(0),(),0);hi=None
 for i,j,k in combinations(ix,3):
  for s in (1,-1):
   a,b=(l,u)if s==1 else (u,l)
   def gap(t):
    return s*((x[k]-x[i])*(x[j]+t)*b[j]-(x[k]-x[j])*(x[i]+t)*a[i]-(x[j]-x[i])*(x[k]+t)*a[k])
   c=gap(0);d=gap(1)-c
   if not d:
    if c<0:return {'impossible_constant':[i,j,k,s]}
   else:
    v=(-c/d,(i,j,k),s)
    if d>0 and v[0]>lo[0]:lo=v
    if d<0 and (not hi or v[0]<hi[0]):hi=v
 if hi and (hi[0]<=0 or hi[0]<lo[0]):
  return {'lower':[str(lo[0]),*lo[1],lo[2]],'upper':[str(hi[0]),*hi[1],hi[2]]}

def record(g,r):
 x=[F(v)for v,_,s in r];l=[min(map(F,s))for _,_,s in r];u=[max(map(F,s))for _,_,s in r]
 blocks,h,cert=explore(r)
 simple={'C1':'3 47 1024','C2':'9 89 128','C3':'3 14 512','C4':'1.1 6 16','C5':'2.4 8 128'}
 mixed={('E2',(4,5,6)):'.021 1.722 .4 86.314 30',('E2',(4,5,7)):'.0226 1.382 .3 121.008 40',
  ('E2',(4,6,7)):'.0124 .7245 .05 668.235 200',('E3',(6,7)):'.3473 .33 2 239.45 80'}
 def solution(c,curve):
  ix=[i for i in range(len(x))if i not in c]
  if g in simple:curve=simple[g].split()
  if (g,c)in mixed:curve=mixed[g,c].split()
  a,*p=map(F,curve)
  assert all(t>0 for t in p)
  assert all(l[i]<=a+sum(A*x[i]/(x[i]+k)for A,k in zip(p[::2],p[1::2]))<=u[i] for i in ix)
  conflict=single_bound(x,l,u,ix)
  assert bool(conflict)==(len(p)>2)
  return dict(omit=c,omit_nm=[str(x[i])for i in c],sheet_rows=[r[i][1]for i in c],
   curve=curve,single=not conflict,K_exclusion=conflict)
 sols=[solution(c,v)for c,v in cert.items()]
 j=len(sols[0]['omit'])
 s=dict(minimal=j,solutions=sols,counts=dict(Counter(blocks.values())),
    increasing_concave_feasible=all(v<=t for v,t in zip(h,u)),majorant=list(map(str,h)),
    blockers=[dict(indices=k,reason=v)for k,v in blocks.items()])
 if not any(o['single']for o in sols):
  assert g=='E2'
  s.update(single_minimal=j+1,single_example=solution((1,4,5,6),['.005','94.64','32']))
 else:s['single_minimal']=j
 return s

if __name__=='__main__':
 D={**source(),**json.loads(Path('source/extra.json').read_bytes())}
 out={g:record(g,r)for g,r in D.items()}
 for g,v in out.items():print(g,v['minimal'],v['single_minimal'],[s['sheet_rows']for s in v['solutions']])
 dump('drop.json',out)
 for r in D['E1']:
  if r[1]==8:r[2]=r[2][:-1]
 dump('drop_missing.json',record('E1',D['E1']))
