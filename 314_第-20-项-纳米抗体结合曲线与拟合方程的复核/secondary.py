"""Secondary comparisons. Reproduce unsuccessful as well as positive results."""
from audit import *
from scipy.optimize import curve_fit
extra=[];tail=[];ranges=[]
D,T,R=extract_sheet()
times={'1':[60,75,100,125],'5':[620,650,700,750],'6':[60,75,100,125],'7':[680,700,750,800],'13':[620,650,700,750]}
for n,tt in times.items():
 a=D[n]
 for t in tt:
  q=np.median(a[np.abs(a[:,0]-t)<.49,1:],axis=0)
  tail.append(dict(nAb=n,t=t,count=len(q),max_RU=q.max(),min_RU=q.min(),median_RU=np.median(q),positive_count=int((q>0).sum())))
save('tail',tail)
# Plotting only, no claim that a curve must intersect noisy data.
for j,n in enumerate(config):
 rows=[];m=146+5*j
 for i,v in enumerate(R[:len(T[n])]):
  y=[v[col(m+l)]for l in range(1,4)if v[col(m+l)]is not None];x=v[col(m)]
  if not x:continue
  rows.append((x,y,col(m)+str(i+4)))
 omit={'EQ9','EV7','FA11'}
 for key,keep in [('all',rows),('exclude_three',[r for r in rows if r[2] not in omit])]:
  x=np.array([a for a,b,c in keep]);l=np.array([min(b)for a,b,c in keep]);h=np.array([max(b)for a,b,c in keep])
  low,high=bound(lambda e:compatible(x,x,l-e,h+e))
  for free in (False,True):
   p,se,ss=fit([(x,v)for x,y,cell in keep for v in y],free)
   ranges.append(dict(nAb=n,case=key,estimate=p[1],free=free,se=se,min_extra_RU_fixed_low=low,min_extra_RU_fixed_high=high))
save('sensitivity',ranges)
other=dict(sheet(xlsx('45419'),'Supp Fig 3',20))
def f(x,b,k,a):return b*x/(x+k)+a
def h(x,b,k,p,a):return b*x**p/(x**p+k**p)+a
for j,n in enumerate(config):
 if n=='5':continue
 m=53+3*j
 x,y=np.array([(other[k][col(m)]/1000,other[k][col(m+1)])for k in range(4,11)]).T
 for g,ini in [(f,[y.max(),.5,0]),(h,[y.max(),.5,1,0])]:
  p,c=curve_fit(g,x,y,p0=ini,bounds=([0]*(len(ini)-1)+[-np.inf],np.inf),max_nfev=5000)
  bad=bool(abs(p[-1])>10*y.max() or np.linalg.cond(c)>1e14)
  extra.append(dict(nAb=n,formula=g.__name__,midpoint=p[1]if not bad else '',se=c[1,1]**.5 if not bad else '',condition=np.linalg.cond(c),unstable=bad))
save('bli_exploratory',extra)
print('tail, sensitivity, exploratory BLI complete')
