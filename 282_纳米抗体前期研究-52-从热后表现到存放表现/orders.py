"""Exact interval widths. Positive gap(s,t) forces signal s above t."""
from readings import *
from functools import lru_cache
from collections import defaultdict
def data():
 d=defaultdict(dict)
 for r in inp('points.csv'):
  if r['status']!='missing':d[r['panel'],int(r['pos'])][r['series']]=(Q(r['y_lo']),Q(r['y_hi']))
 return d
D=data()
def subset(p):
 return tuple(t for t in D if t[0]==p and (p=='J' or t[1]>int(p!='F')))
F,J,U,V=map(subset,('F','J','WA','WB'))
def select(b,omit):return tuple(x for x in b if x[1]not in omit)
def comps(p):
 return labels if p=='F'else tuple('ABCD'if p=='J'else 'AB')
def seq(b):
 return tuple(itertools.permutations(comps(b[0][0])))
def oid(o):return 'K%02d'%(tuple(itertools.permutations(labels if len(o)==4 and 'LD'in o else tuple('ABCD'if len(o)==4 else 'AB'))).index(o)+1)
frozen=tuple(o for o,r in zip(allorders,read('freeze'))if r['frozen']=='1')
def ranked(n,field,keys):
 a={r['series']:Q(r[field])for r in read(n)if r['series']in keys}
 assert set(a)==set(keys)
 return tuple(sorted(a,key=a.get))
Tm=ranked('transitions','Tm',labels)
Ton=ranked('transitions','Tonset',labels)
jt=ranked('tableI','midpoint','ABCD')
jh=ranked('tableI','half_life','ABCD')
def roles(p):
 return [('Tm',Tm),('onset',Ton)]+[('frozen_'+oid(o),o)for o in frozen]if p=='F'else [('Tm',jt),('half_life',jh)]if p=='J'else []
@lru_cache(None)
def gap(u,v,a,b,e,mode='band'):
 p=u[0]
 assert p==v[0]
 if a not in D[u]or b not in D[v]:return Q(0)
 x,z=D[u][a],D[v][b]
 low,high,l,h=axis(p)
 if mode=='mid':s=mid(z)-mid(x)
 else:s=z[0]-x[1]
 return max(Q(0),(s-2*e)*(h-l)/(low-high+2*e))
def losses(block,e,mode='band'):
 os=seq(block)
 g=[{(a,b):gap(x,x,a,b,e,mode)/2 for a,b in itertools.permutations(comps(x[0]),2)}for x in block]
 return {o:tuple(max(d[a,b]for a,b in itertools.combinations(o,2))for d in g)for o in os}
def inv(block,o,e):
 nums=[];den=[]
 for x in block:
  k=sum(gap(x,x,a,b,e)>0 for a,b in itertools.combinations(o,2))
  n=k+sum(gap(x,x,b,a,e)>0 for a,b in itertools.combinations(o,2))
  if n:nums.append(k);den.append(n)
 return (sum(nums),sum(den),dec(Q(sum(nums),sum(den)))if den else '',dec(sum(Q(a,b)for a,b in zip(nums,den))/len(den))if den else '',len(den))
def cover(m):
 n=len(next(iter(m.values())))
 full=(1<<n)-1;ms=set(sum((1<<j) for j,w in enumerate(row)if w==0)for row in m.values())
 @lru_cache(None)
 def cost(mask):
  if mask==0:return 0
  return min(1+cost(mask&~q)for q in ms if q&(mask&-mask))
 return n-max(q.bit_count()for q in ms),cost(full)
def temporal(block,e):
 keys=comps(block[0][0])
 def bnd(a,b):
  return max((gap(v,u,a,b,e)/2 for i,u in enumerate(block)for v in block[i:]if u[0]==v[0]),default=Q(0))
 only=max(bnd(a,a)for a in keys)
 mat={(a,b):bnd(a,b)for a,b in itertools.permutations(keys,2)}
 return only,min(max([only]+[mat[a,b]for a,b in itertools.combinations(o,2)])for o in seq(block))
def segment(m):
 n=len(next(iter(m.values())))
 h={(a,b):min(max(row[a:b])for row in m.values())for a in range(n)for b in range(a+1,n+1)}
 p={0:Q(0)};result=[]
 for k in range(1,n+1):
  p={b:min(max(p[a],h[a,b])for a in p if a<b)for b in range(k,n+1)}
  result.append(p[n])
 return result
cases={'F':F,'F_clear':select(F,{5,14}),'F_strict':select(F,{int(r['day'])for r in read('independent_flags')}),'F_zero':(('F',0),)+F,
'J':J,'J_no10':select(J,{10}),'J_no11':J[:-1],'J_clear':select(J,{1,3,4,6,11}),'J_complete_below':J[6:10],'J_early':J[:6],'J_tail_no10':select(J[6:],{10}),
'WA':U,'WB':V,'W':U+V,'WA_clear':select(U,{3}),'WB_clear':select(V,{2,3,4,6})}
main=('F','J','WA','WB','W')
def run():
 st=[];pred=[];pairs=[];loo=[];cuts=[];dist=[];extra=[];move=[]
 for name,block in cases.items():
  p=block[0][0];keys=comps(p)
  for e in ((0,1,2,3,5,10,20) if name in main else (2,5)):
   m=losses(block,e)
   worst={o:max(x)for o,x in m.items()}
   best=min(worst.values());con=max(worst.values());winners=[o for o in m if worst[o]==best]
   signs=[]
   for a,b in itertools.combinations(keys,2):
    both=[[gap(u,u,c,d,e)for u in block]for c,d in ((a,b),(b,a))]
    signs.append(all(any(x)for x in both))
    pairs.append([name,e,a,b]+[v for ar in both for v in (sum(x>0 for x in ar),dec(max(ar)),' '.join(f'{u[0]}{u[1]}'for x,u in zip(ar,block)if x>0))]+[int(signs[-1])])
   s=segment(m)if name!='W'else []
   t=temporal(block,e)
   st.append((name,e,len(block),sum(signs),len(signs),dec(best),len(winners),dec(con),*cover(m),next((i+1 for i,x in enumerate(s)if x==0),''),*map(dec,t),str(best)))
   if name in main:
    for h,val in enumerate(s):cuts.append((name,e,h+1,dec(val),str(val)))
    for o,v in worst.items():dist.append((name,e,oid(o),dec(v),int(v==best),*inv(block,o,e),str(v)))
    for delta in (0,Q('0.5'),1,2,3,4,5,7,10):
     red={o:tuple(max(Q(0),r-delta)for r in x)for o,x in m.items()}
     extra.append((name,e,dec(delta),dec(max(Q(0),best-delta)),*cover(red)))
   for desc,o in roles(p):
    v=worst[o]
    pred.append((name,e,desc,dec(v),dec(v-best),sum(q<v for q in worst.values()),sum(q==v for q in worst.values()),*inv(block,o,e),str(v)))
   if e in (2,5)and name in main:
    for j,(p0,i)in enumerate(block):
     vals={o:max(x[:j]+x[j+1:])for o,x in m.items()}
     loo.append((name,e,p0,i,dec(min(vals.values())),*[dec(vals[o])for l,o in roles(p)],*['']*(4-len(roles(p)))))
   if name in ('WA','WB'):
    m2=losses(V if name=='WA'else U,e)
    vs=[max(m2[o])for o in winners]
    move.append((name,e,len(winners),dec(best),dec(min(vs)),dec(max(vs)),dec(min(map(max,m2.values())))))
  if name in main:
   mm=losses(block,0,'mid')
   for ty,o in roles(p)+[('best',min(mm,key=lambda o:max(mm[o])))]:
    pred.append((name,'centers',ty,dec(max(mm[o])),'','','','','','','','',str(max(mm[o]))))
 put('summary.csv','case px positions reversed pairs best n_best constant remove orders segments within joint best_exact',st)
 put('scores.csv','case px model max_loss regret n_better n_tied disagreements resolved pooled daily days exact',pred)
 put('pairwise.csv','case px a b n_ab max_ab positions_ab n_ba max_ba positions_ba reversal',pairs)
 put('orders.csv','case px order max_loss is_best disagreements resolved pooled daily days exact',dist)
 put('leave_one.csv','case px panel omitted best Tm second_score frozen_1 frozen_2',loo)
 put('segments.csv','case px segments best exact',cuts)
 put('tolerance.csv','case px extra_pp remaining remove orders',extra)
 put('transfer.csv','train px ties best_train min_test max_test best_test',move)
if __name__=='__main__':run()
