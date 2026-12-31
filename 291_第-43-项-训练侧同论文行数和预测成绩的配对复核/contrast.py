"""Same-item score changes. Positive is better with more same-paper training rows."""
from data import *
from statistics import median
def acc(t,i,j):
 if Y[i]<Y[j]:i,j=j,i
 return 50*(1+np.sign(P[t,i]-P[t,j]))
@lru_cache(None)
def controls(g,t,a,u,b,k):
 keep=[i for i in fits[t,a]if F[i][u]==b and Q[i]!=g]
 if k<0:
  return len(keep),np.mean(E[t,keep]-E[u,keep],axis=0)if keep else None
 edges=[(i,j)if Y[i]>Y[j]else (j,i)for i,j in combinations(keep,2)if Q[i]!=Q[j]and Y[i]!=Y[j]and binof(i,j)==k]
 if not edges:return 0,None
 x,y=zip(*edges)
 vals=[np.sign(P[w,x,:]-P[w,y,:])for w in (t,u)]
 return len(x),50*(vals[1]-vals[0]).mean(axis=0)
def obs(kind,**kwargs):
 for i,j,l,h,steps in points(kind,**kwargs):
  g=Q[i];low=[];high=[];ctrl=[];counts=[]
  for a,b in steps:
   low.append(acc(a,i,j)if j else E[a,i]);high.append(acc(b,i,j)if j else E[b,i])
   n,c=controls(g,a,F[i][a],b,F[i][b],binof(i,j)if j else -1)
   counts.append(n)
   if n:ctrl.append(c)
  v=np.mean(low,0);w=np.mean(high,0);d=(w-v)if j else (v-w)
  adjust=d-np.mean(ctrl,0)if min(counts)else np.full(56,np.nan)
  yield dict(i=i,j=j,g=g,l=l,h=h,steps=steps,counts=counts,low=v,high=w,raw=d,adj=adjust)
def avg(rows,key):return np.mean([r[key] for r in rows],axis=0)
def round8(x):return round(float(x),8)if np.isfinite(x)else ''
def col(v):return [round8(x) for x in v]
def subset(rows,which='all',k='raw'):
 return [r for r in rows if (which=='all'or (r['l']==0)==(which=='zero'))and np.isfinite(r[k]).all()]
def cluster(rows):
 groups=defaultdict(list)
 for a in rows:groups[a['g']].append(a)
 return dict(sorted(groups.items()))
def block(rows,k):return np.mean([avg(x,k)for x in cluster(rows).values()],axis=0)
def describe(rows,key,boot=False):
 x=cluster(rows)
 if not x:return [0,0]+['']*12
 v=np.array([avg(u,key)for u in x.values()]);a=v.mean(1);e=v.mean(0)
 q=['',''];j=['','']
 if boot and len(a)>1:
  sim=np.random.default_rng(20261229).choice(a,(10000,len(a))).mean(1)
  q=col(np.quantile(sim,[.025,.975]));loo=(a.sum()-a)/(len(a)-1);j=col([loo.min(),loo.max()])
 return [len(rows),len(x),*col([block(rows,'low').mean(),block(rows,'high').mean(),a.mean(),avg(rows,key).mean()]),sum(a>1e-12),sum(a< -1e-12),sum(e>1e-12),sum(e< -1e-12),*q,*j]
def run():
 detail=[];bydoc=[];bymodel=[];res=[];rem=[];bystep=[]
 for kind in ['pair','row']:
  base=list(obs(kind))
  for x in base:
   i=x['i']
   detail.append([kind,x['g'],i,x['j']or '',x['l'],x['h'],len(x['steps']),min(x['counts']),*col(x[s].mean()for s in ['low','high','raw','adj'])])
   for (a,b),m in zip(x['steps'],x['counts']):
    bystep.append([kind,x['g'],i,x['j']or '',a+1,F[i][a],b+1,F[i][b],m])
  for g,v in cluster(base).items():
   u=subset(v,'all','adj')
   bydoc.append([kind,g,doi[g],len(v),sum(r['l']==0 for r in v),len(u),*col([avg(v,'low').mean(),avg(v,'high').mean(),avg(v,'raw').mean(),avg(u,'adj').mean() if u else np.nan])])
  for key in ['raw','adj']:
   ab=subset(base,k=key);bv=block(ab,key);pv=avg(ab,key)
   for k in A:bymodel.append([kind,key,k+1,M[k],*col([bv[k],pv[k]])])
  for method,allrows in [('primary',base),('unique403',list(obs(kind,scope=403))),('all_contrasts',list(obs(kind,allpairs=True)))]:
   for which in ('all','zero','positive'):
    for key in ['raw','adj']:
     a=subset(allrows,which,key);v=describe(a,key,method=='primary')
     if method=='primary':print(kind,method,which,key,v)
     res.append([kind,method,which,key,*v])
  for t,a in product(R,R):
   q=list(obs(kind,drop=(t,a)))
   for key in ['raw','adj']:
    v=describe(subset(q,k=key),key)
    rem.append([kind,t+1,a,key,v[0],v[1],v[4],v[5]])
 out('items','type paper i j low_n high_n contrasts min_controls low high delta adjusted',detail)
 out('steps','type paper i j low_round low_fold high_round high_fold controls',bystep)
 out('papers','type paper doi items zero with_control low high delta adjusted',bydoc)
 out('settings','type version index setting paper_mean item_mean',bymodel)
 out('summary','type method subset version items papers low high paper_mean item_mean papers_better papers_worse settings_better settings_worse boot025 boot975 loo_min loo_max',res)
 out('drop_fit','type round fold version items papers paper_mean item_mean',rem)
if __name__=='__main__':run()
