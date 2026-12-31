"""Retrospective score accounting, exact fractions for comparisons."""
from shared import *
from statistics import median
def metric(v,m):
 e=[F(x[m]-x['actual'],100)for x in v];mu=average(e)
 a,b,c=average(list(map(abs,e))),average([z*z for z in e]),mu**2
 d=average([(z-mu)**2 for z in e]);assert b==c+d
 counts=Counter()
 for x,y in itertools.combinations(v,2):
  if x['method']!=y['method']or x['actual']==y['actual']:continue
  p=(x[m]-y[m])*(x['actual']-y['actual']);counts[(p>0)-(p<0)]+=1
 n=sum(counts.values());h=counts[1]+F(counts[0],2)
 return a,b,c,d,n,counts[1],counts[0],h,h/n if n else ''
def flat(g):return list(itertools.chain(*g.values()))
def scenarios():
 return dict(all=G,doi=D,multi=M,morepairs={a:g for a,g in M.items()if metric(g,'first')[4]>1},
 singles={a:g for a,g in D.items()if len(g)==1},other12={a:g for a,g in D.items()if a not in ('D13','D14')},extra=U,
 joined=dict(D,X=flat(U)),distinct=dict(D,**{'X'+r['row']:[r]for r in flat(U)}))
def run():
 detail={(a,m):metric(g,m)for a,g in G.items()for m in models}
 out('group_scores','group method n model MAE MSE center within pairs correct ties credit rate',
  [(a,G[a][0]['method'],len(G[a]),m,*v)for (a,m),v in sorted(detail.items())])
 agg=[];rank=[]
 for tag,g in scenarios().items():
  for m in models:
   v=[metric(q,m)for q in g.values()]
   for w in ('row','group'):
    weights=[len(q) if w=='row'else 1 for q in g.values()]
    agg.append((tag,w,len(g),size(g),m,*[F(sum(x[i]*p for x,p in zip(v,weights)),sum(weights))for i in range(4)]))
   if tag not in ('multi','morepairs'):continue
   n=sum(x[4]for x in v);credit=sum(x[7]for x in v);r=[x[8]for x in v]
   loo=[F(sum(r)-z,len(r)-1)for z in r]
   rank.append((tag,m,len(r),n,credit,credit/n,average(r),min(loo),max(loo)))
 out('scores','scope weight groups n model MAE MSE center within',agg)
 out('rank','scope model groups pairs credit pooled equal loo_min loo_max',rank)
 subs=[];tests=[];leaves=[];directions=[]
 for a,b in pairs:
  eff=[detail[k,a][0]-detail[k,b][0]for k in D]
  scale=math.lcm(*(z.denominator for z in eff));v=[int(z*scale)for z in eff]
  n=len(v);obs=sum(v);above=tie=0
  for k in range(1,n+1):
   t=[sum(x)for x in itertools.combinations(v,k)];pos=sum(x>0 for x in t);neg=sum(x<0 for x in t)
   subs.append((a,b,k,n-k,len(t),neg,len(t)-pos-neg,pos,F(min(t),k*scale),F(max(t),k*scale)))
   above+=sum(abs(obs-2*z)>abs(obs)for z in t)
   tie+=sum(abs(obs-2*z)==abs(obs)for z in t)
  tail=above+tie+1
  p=sum(z>0 for z in v);q=sum(z<0 for z in v)
  signs=min(2**(p+q),2*sum(comb(p+q,i)for i in range(min(p,q)+1)))
  tests.append((a,b,n,q,n-q-p,p,average(eff),tail,2**n,F(tail,2**n),signs,2**(p+q),F(signs,2**(p+q))))
  for k,d in zip(D,eff):
   leaves.append((a,b,k,len(D[k]),d,(sum(eff)-d)/(n-1)))
  for name in ('multi','morepairs'):
   groups=scenarios()[name]
   ds={g:detail[g,a][-1]-detail[g,b][-1]for g in groups}
   loo=[(sum(ds.values())-v)/(len(ds)-1)for v in ds.values()]
   directions.append((a,b,name,average(list(ds.values())),min(loo),max(loo),sum(d>0 for d in ds.values()),sum(d==0 for d in ds.values()),sum(d<0 for d in ds.values())))
 out('subsets','left right kept excluded count neg zero pos low high',subs)
 out('comparisons','left right n neg zero pos delta flips total fraction signs sign_total sign_fraction',tests)
 out('leave','left right omitted n effect remaining',leaves)
 out('rank_diffs','left right scope delta loo_min loo_max pos zero neg',directions)
 transfer()
 six()
def transfer():
 sums=defaultdict(list)
 for k,g in D.items():
  def train(f):return average([average([f(r)for r in h])for j,h in D.items()if j!=k])
  x,y=train(lambda t:t['first']),train(lambda t:t['actual'])
  b=train(lambda t:(t['first']-x)*(t['actual']-y))/train(lambda t:(t['first']-x)**2)
  e=[F(t['first']-t['actual'])for t in g]
  for code,dev in [('first',e),('final',[t['final']-t['actual']for t in g]),
   ('others_location',[z-x+y for z in e]),('others_line',[y+b*(t['first']-x)-t['actual']for t in g]),
   ('oracle_median',[z-median(e)for z in e]),('oracle_mean',[z-average(e)for z in e])]:
   for group in (['doi','multi'] if k in M else ['doi']):
    sums[group,code].append((average([abs(z)for z in dev])/100,average([z*z for z in dev])/10000))
 result=[]
 for (group,code),xs in sums.items():
  ref=sums[group,'first']
  result.append((group,code,len(xs),*[average([v[j]for v in xs])for j in (0,1)],*[sum(v[j]<q[j]for v,q in zip(xs,ref))for j in (0,1)]))
 out('controls','scope version groups MAE MSE better_MAE better_MSE',result)
def six():
 v=read('source/scores6');keys=list(v[0])[2:];r=[]
 def values(k):return [F(z[k])for z in v]
 y=values('actual')
 def norm(x):return [a-average(x)for a in x]
 for m in keys:
  t=values(m);e=[a-b for a,b in zip(t,y)]
  sq=sum(a*b for a,b in zip(norm(t),norm(y)))**2/(sum(x*x for x in norm(y))*sum(x*x for x in norm(t)))
  ref=values('final')
  r.append((m,average([abs(z)for z in e]),average([z*z for z in e]),sq,sum(abs(a-b)>abs(c-b)for a,b,c in zip(t,y,ref)),sum(a==b for a,b in zip(t,values('TEMPRO_original')))))
 out('six','column MAE MSE Pearson_squared final_better same_as_S11_TEMPRO',r)
 out('six_match','archive paper within_0_005 minimum_distance',[(m,n,sum(any(abs(a-b)<=F(1,200)for b in values(n))for a in values(m)),min(abs(a-b)for a in values(m)for b in values(n)))for m in keys[2:4]for n in keys[4:]])
if __name__=='__main__':run()
