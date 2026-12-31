"""Statistics on figure coordinates, separately by panel."""
from common import *
def span(terms,x):
 # Average over plotted horizontal extent with correct, unequal G spacings.
 assert len(x)==len(terms)and len(x)>1
 return tuple(sum((v[k]+u[k])*(t-s)/2 for u,v,s,t in zip(terms,terms[1:],x,x[1:]))/(x[-1]-x[0])for k in (0,1))
def drop(p,a,b,keep):
 v=[diff(p,j,a,b)for j in keep];x=[panel[p][j-1]for j in keep]
 if any(r[0]==''for r in v):return None
 return [sum(r[0]>0 for r in v),sum(r[1]<0 for r in v),sum(r[0]<=0<=r[1]for r in v),*span(v,x),max(0,-min(x[1]for x in v))]
def threshold(p,s):
 z=[point(p,j,s)for j in pos(p)]
 if ''in sum((list(r)for r in z),[]):return 'unknown','',''
 x=panel[p];low=[v for v,r in zip(x,z)if r[1]<50];high=[v for v,r in zip(x,z)if r[0]>50]
 if len(high)==len(x):return 'all_above',x[-1],''
 if len(low)==len(x):return 'all_below','',x[0]
 if low and high and max(high)<min(low):return 'bracket',max(high),min(low)
 return 'ambiguous','',''
def calc():
 data=[];deltas=[];tabs=[];loo=[];ranks=[];cross=[];brackets=[]
 for p,x in panel.items():
  for j,z in enumerate(x,1):
   for s in allseries:data.append((p,j,z,s,*obtain(p,j,s)))
   for a,b in pairs+[('PS','PD'),('BS','PS'),('BD','PD')]:
    sa=obtain(p,j,a);sb=obtain(p,j,b)
    v=sa[0]-sb[0]if ''not in (sa[0],sb[0])else ''
    deltas.append((p,j,z,a,b,v,*diff(p,j,a,b)))
   for e in [2,5,10]:
    vals=[diff(p,j,a,b,e)for a,b in pairs]
    for name,vs in [('all',vals),('within_format',vals[:2]),('matched',vals[2:4])]:
     n=sum(h<0 for l,h in vs);yes=sum(l>0 for l,h in vs)
     ranks.append((p,j,z,e,name,len(vs),yes,n,len(vs)-n-yes,max([0]+[-v[1] for v in vs])/2))
  for s in allseries:brackets.append((p,s,*threshold(p,s)))
  for a,b in pairs+[('PS','PD'),('BS','PS'),('BD','PD')]:
   for j in [0,*pos(p),-1]:
    keep=[i for i in pos(p) if i!=j and (j!=-1 or i not in ([2,7]if p=='G'else[1]))]
    t=drop(p,a,b,keep)
    if t is None:continue
    rec=(p,a,b,j,len(keep),*t);loo.append(rec)
    if j==0:tabs.append(rec)
 for j,p in [(2,'H'),(7,'I')]:
  for s in allseries:
   v,w=obtain('G',j,s),obtain(p,1,s)
   if ''in (v[1],w[1]):continue
   z=w[0]-v[0]if ''not in (w[0],v[0])else ''
   cross.append((j,p,s,z,*[u for e in [2,5,8]for u in subtract(point(p,1,s,e),point('G',j,s,e))]))
 emit('readings','panel pos label series centre low high source pixel_first pixel_last',data)
 emit('differences','panel pos label left right centre low high',deltas)
 head='panel left right omitted size pos neg unresolved area_min area_max guaranteed_reverse'
 emit('panels',head,tabs);emit('deletions',head,loo)
 emit('crossings','pos panel series delta low high low5 high5 low8 high8',cross)
 emit('orders','panel pos label px scope pairs agree reverse unclear min_error',ranks)
 emit('brackets','panel series status last_above first_below',brackets)
if __name__=='__main__':calc()
