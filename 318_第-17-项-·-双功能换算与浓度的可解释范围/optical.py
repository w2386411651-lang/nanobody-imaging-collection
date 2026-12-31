"""Table 2.2 and 2.3 readouts for matched labels. Exact rational vertex enumeration."""
from readouts import *
def solve(rows):
 a=[list(m)+[r]for m,r in rows]
 for j in range(4):
  y=next((i for i in range(j,4)if a[i][j]),None)
  if y is None:return
  a[j],a[y]=a[y],a[j]
  a[j]=[v/a[j][j]for v in a[j]]
  for i in range(4):
   if j!=i:a[i]=[x-a[i][j]*z for x,z in zip(a[i],a[j])]
 return [r[-1]for r in a]
def mixture(t,cols='XY',unit=True):
 rows={r['id']:r for r in data('fluorescence')}
 def point(i,k,sign):return F(rows[i][k])+sign*t*F(rows[i]['d'+k])
 c=[([F(-(i==j))for j in range(4)],F(0))for i in range(4)]
 for k in cols:
  for z in (1,-1):
   c.append(([z*point(i,k,-z)for i in 'ACDE'],z*point('B',k,z)))
 eq=[([F(1)]*4,F(1))]if unit else []
 def ok(x):
  return all(sum(a*b for a,b in zip(m,x))<=r for m,r in c)
 vertices=[x for sel in combinations(c,4-len(eq))if (x:=solve(eq+list(sel)))and ok(x)]
 if not vertices:return None
 def info(x):return dict(w=x,absolute=x[0],share=x[0]/sum(x))
 return {k:{op:fun(map(info,vertices),key=lambda d:d[k]) for op,fun in [('low',min),('high',max)]}for k in ['absolute','share']}
def optical():
 d={str(t)+k+('_fixed'if unit else '_free'):mixture(t,k,unit)for k in ['XY','XYS']for unit in [True,False]for t in [0,1,2]}
 assert d['1XY_fixed']['absolute']['low']['absolute']==F(316621,469537)
 a,b,c,e=d['1XY_free']['absolute']['low']['w']
 assert b==c==0 and a==F(291499,434781) and a/(a+e)==F(291499,459140)
 assert 3193*a+1064*e==2551 and 5*a+274*e==109
 q=F('0.6231')
 d['counterexample']=dict(q=q,scale_A=a/q,scale_E=e/(1-q))
 qlo,qhi=F('0.38595155219278954'),F('0.6231423777564719')
 d['prior_q']=[qlo,qhi]
 return d
if __name__=='__main__':save('optical',optical())
