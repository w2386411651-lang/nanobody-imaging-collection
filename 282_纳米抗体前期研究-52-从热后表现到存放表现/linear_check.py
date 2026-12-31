"""Optional independent LP check. Needs NumPy, SciPy. Does not write results."""
import numpy as np
from scipy.optimize import linprog
from orders import *
def test(block,o,base,e,extra):
 s,t,l,h=axis(block[0][0])
 r=float(e+extra*(s-t)/(h-l));keys=[(u,a)for u in block for a in D[u]]
 n=len(keys)+1
 def edges(O):
  for u in block:
   for a,b in itertools.combinations([k for k in O if k in D[u]],2):
    v=np.zeros(n)
    v[keys.index((u,b))]=1;v[keys.index((u,a))]=-1;v[-1]=-1
    yield v
  z=np.zeros(n);z[-1]=-1;yield z
 m=np.array(list(edges(base)))
 bounds=[(float(D[u][a][0])-r,float(D[u][a][1])+r)for u,a in keys]+[(0,None)]
 # Inequalities define a global epigraph for the base order. Each other edge gets one LP.
 def solve(c):
  f=linprog(-c,A_ub=m,b_ub=np.zeros(len(m)),bounds=bounds,method='highs')
  assert f.success
  return -f.fun
 ans=max(solve(v)for v in edges(o))
 return ans*(h-l)/float(s-t+(-2 if ans>0 else 2)*e)/2
if __name__=='__main__':
 n=0
 for r in inp('paired.csv'):
  if r['case']not in ('F','J','J_no10')or r['model']=='onset' or r['px'] not in ('2','5')or r['add_pp_nominal']not in ('0.0','0.25','7.0'):continue
  b=cases[r['case']];roles0=dict(roles(b[0][0]));a=roles0[r['model']];t=roles0['Tm']
  for x,y,k,sg in [(a,t,'high',1),(t,a,'low',-1)]:
   v=test(b,x,y,int(r['px']),Q(r['add_pp_nominal']))
   assert abs(v-sg*float(r[k]))<1e-7
   n+=1
 from rank_bounds import difference_bounds
 for name in ['F','J','J_no11','J_no10','J_clear']:
  block=cases[name]
  refs=roles(name[0])
  base=refs[0][1] if name=='F' else refs[0][1][::-1]
  for ty,o in refs[1:]:
   if ty=='onset':continue
   rec=next(row for row in inp('radius.csv')if row['case']==name and row['model']==ty and row['reference']==('Tm'if name=='F'else 'reverse'))
   u=Q(rec['tie_exact']);v=Q(rec['worse_exact'])
   z,t,l,h=axis(block[0][0])
   for e in sorted({u,v,v+1}):
    ans=test(block,o,base,e,Q(0))
    upper=difference_bounds([D[p]for p in block],o,base,e)[1]
    delta=upper*(h-l)/(z-t+(-2 if upper>0 else 2)*e)
    assert abs(ans-float(delta))<1e-7
    n+=1
 print(n,'endpoints confirmed by LP')
