"""Controls independent of the main projection and angle parametrization."""
from audit import *
from math import fsum,cos,sin,pi
import radius,check_bound,contextlib,io
def check_radius():
 # Solve the boundary equation separately on rays of the 2D plane.
 a=[float(t['actual'])for t in raw]
 b=[float(t['NBsTem'])for t in raw]
 av=fsum(a)/len(a)
 centered=[x-av for x in a]
 bv=fsum(b)/len(b)
 B=[x-bv for x in b]
 err=[(float(t['NanoMelt'])-float(t['actual']))if t['NanoMelt']else 0. for t in raw]
 y=fsum(x*x for x in centered)
 w=fsum(x*x for x in B)
 target=fsum(u*v for u,v in zip(centered,B))**2/w
 q=[x for x,t in zip(centered,raw)if not t['NanoMelt']]
 A=y+fsum(x*v for x,v in zip(err,centered))
 D0=2*A-y+fsum(v*v for v in err)-fsum(err)**2/len(a)
 m=len(q);p=fsum(q)/sqrt(m);s=sqrt(fsum(v*v for v in q)-p*p)
 def distance(t):
  u=p*cos(t)+s*sin(t);v=sqrt(m)*cos(t)
  c=D0-A*A/target
  l=u*(1-A/target)-v*fsum(err)/len(a)
  h=1-v*v/len(a)-u*u/target
  return (sqrt(l*l-h*c)-l)/(h*sqrt(m))
 step=2*pi/4096
 for sign,(_,_,_,_,_,r)in zip([1,-1],radius.curve(raw)):
  g=lambda v:sign*distance(v)
  v=min((step*i for i in range(4096)),key=g)
  left,right=v-step,v+step
  for _ in range(85):
   x=(2*left+right)/3;z=(left+2*right)/3
   if g(x)<g(z):right=z
   else:left=x
  assert abs(distance((left+right)/2)-r)<2e-11
def check_data():
 by=defaultdict(list)
 for t in read('source/orders'):by[t['version']].append(int(t['label_id']))
 assert by['feb19']==list(range(1,132)) and sorted(by['mar5'])==by['feb19']
 assert by['mar5']==by['feb21']and by['apr24']==by['apr24b']
 assert by['apr24']==[int(t['row131'])for t in sorted(raw,key=lambda t:int(t['row118']or 0))if t['row118']]
 a=[x for x in by['mar5']if states[x]=='context']
 b=[x for x in by['apr24']if states[x]=='context']
 assert len(a)==102 and a==b
 assert Counter(states.values())=={'context':102,'both':16,'minus':13}
 assert len(read('source/version83'))==83 and len(set(t['row83']for t in read('source/version83')))==83
 q={x['row118']:x for x in raw if x['row118']}
 z=[t for t in read('source/version83')if t['row118']]
 assert len(z)==len(set(t['row118']for t in z))==46
 assert all(d(t['NBsTem_Feb'])!=d(q[t['row118']]['actual'])==d(t['NBsTem_final'])==d(q[t['row118']]['NBsTem']) for t in z)
 assert all(d(t['actual'])!=d(q[t['row118']]['actual'])for t in z)
 assert all(d(t['NBsTem_Feb'])!=d(t['NBsTem_final'])for t in read('source/version83'))
def check_bounds():
 s=io.StringIO()
 with contextlib.redirect_stdout(s):check_bound.main()
 z=json.loads(s.getvalue())
 for g,n in zip(['full','no_catalog','nonzero','both'],['all','no_catalog','nonzero_NBsTem_error','both_filters']):
  for t in read('bounds'):
   if t['group']!=g:continue
   c=z[n]
   assert int(t['missing'])==c['missing'] and int(t['total'])==c['n']
   for j,h in zip(('r','MAE','RMSE'),('Pearson','MAE','RMSE')):
    assert abs(float(t[j+('_max'if j=='r'else '_min')])-c['NanoMelt_marginal_best'][h])<1e-10
    assert abs(float(t[j+'_fixed'])-c['fixed_scores'][t['comparator']][h])<1e-10
   assert abs(float(t['r_if_zero'])-c['NanoMelt_Pearson_at_min_errors'])<1e-10
def subsets():
 # Independent test of the projection loss via least squares on the known rows.
 x=[t['NanoMelt']for t in visible];y=[t['actual']for t in visible]
 m=fsum(x)/118;z=fsum(y)/118
 slope=fsum((p-m)*(q-z)for p,q in zip(x,y))/fsum((p-m)**2 for p in x)
 residual=fsum((q-z-slope*(p-m))**2 for p,q in zip(x,y))
 ae=sum(abs(p-q)for p,q in zip(x,y));se=sum((p-q)**2 for p,q in zip(x,y))
 for row in read('subsets'):
  k=int(row['returned']);tally=[0]*3
  for s in itertools.combinations(missing,k):
   data=visible+list(s)
   mu=fsum(t['NBsTem']for t in data)/len(data);v=fsum(t['actual']for t in data)/len(data)
   b=fsum((t['NBsTem']-mu)*(t['actual']-v)for t in data)/fsum((t['NBsTem']-mu)**2 for t in data)
   assert b>0
   rss=fsum((t['actual']-v-b*(t['NBsTem']-mu))**2 for t in data)
   tally[0]+=int(rss>residual)
   tally[1]+=int(sum(abs(t['actual']-t['NBsTem'])for t in data)>ae)
   tally[2]+=int(sum((t['actual']-t['NBsTem'])**2 for t in data)>se)
  assert tally==[int(row['can_win_'+v])for v in ('r','MAE','RMSE')]

def stress_and_counts():
 sm=read('sensitivity')
 import references as z
 for t in sm:
  if t['source']=='additional_missing':continue
  active=[q for q in z.alt if t['source']=='catalog'or z.alt[q][1]]
  base=0;cost=0;gains=[]
  for r in raw:
   i=int(r['row131'])
   x=D(r['actual'])
   m=D(r['NBsTem'])
   keep=r['NanoMelt']and(t['set']=='free13'or states[i]!='both')
   def margin(y):return (abs(D(r['NanoMelt'])-y)if keep else 0)-abs(m-y)
   base+=margin(x)
   q=min([margin(x),margin(z.alt[i][0])])if i in active else margin(x)
   cost+=q;gains.append(margin(x)-q)
  assert cost==D(t['minimum'])and base==D(t['original'])
  n=int(t['min_changes'])
  assert sum(sorted(gains,reverse=True)[:n-1])<base<=sum(sorted(gains,reverse=True)[:n])
 for t in read('reference'):
  k=int(t['bins']);groups=defaultdict(list)
  ysort=sorted(r['actual']for r in R)
  for r in R:
   x=r['actual'];b=(2*ysort.index(x)+ysort.count(x))*k//262
   groups[(b,r['c']*int(t['catalog']))].append(r)
  size=1;best=0
  for v in groups.values():
   a=sorted((r['actual']-r['NanoMelt'])**2 for r in v if r['NanoMelt']!=None)
   h=len(v)-len(a);size*=comb(len(a),h);best+=sum(a[:h])
  assert size==int(t['total'])
  if not size:assert t['status']=='insufficient'
  else:
   assert D(t['min_SSE'])*10000==best
   if k>1:assert best>185048 and t['strict']=='0'and t['equal']=='0'

def verify_files():
 check_data();check_bounds();check_radius();subsets();stress_and_counts()
 assert sum(int(t['subsets'])for t in read('subsets'))==8192
 print('Verified article histories, all 8192 combinations, 4 sets of score bounds and both radii.')
if __name__=='__main__':verify_files()
