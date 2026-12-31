"""Recheck common profiles on an interleaved 10-second grid. No biological rates fitted."""
import os,sys,hashlib
sys.path.insert(0,os.path.abspath('../../.research-deps'))
from shape import *
from scipy.sparse import csr_matrix
tt=list(range(150,701,10))
groups={**{n:[n] for n in labels},**{f'pair{i}':['P'+i,'L'+i]for i in '123'},'all':labels}
variants=[(32,3),(24,3),(40,3),(32,5)]
def extract_rows(old):
 sys.path.insert(0,str(old.resolve()))
 import extract
 old=old.resolve()
 wd=Path().resolve()
 os.chdir(old)
 try:
  for name,digest in [('fig4.png','7a722731b0f649ec5fbdadcbc48c46e4a5903be8c06075a9b9c799570f6dcade'),('suppl.zip','6788d37e99cdebcc9e3742173539e8fd2f7c678f1403549cac2e6f3e60e1bcd4')]:
   assert hashlib.sha256(Path('inputs',name).read_bytes()).hexdigest()==digest
  f,s=extract.load()
 finally:os.chdir(wd)
 rows=[]
 for cut,sec in variants:
  for n,q in axes.items():
   for t in tt:
    runs=extract.ink(f,s,n,q,t,cut,sec)
    share=0 if n=='L1' and t in [530,540,650,660,670,700] else 5 if n=='P2' and t in [650,700] else None
    count=7 if share is None else 6
    assert len(runs)>=count,(cut,sec,n,t,runs)
    gaps=[b[0]-a[1]-1 for a,b in zip(runs,runs[1:])]
    idx=[-1]+sorted(sorted(range(len(gaps)),key=lambda k:-gaps[k])[:count-1])+[len(runs)-1]
    bands=[(runs[a+1][0],runs[b][1])for a,b in zip(idx,idx[1:])]
    if share!=None:bands.insert(share,bands[share])
    for k,(a,b)in enumerate(bands,1):
     if t in ts:assert raw[n,str(t),k,cut,sec]==(a,b),(n,t,k,cut,sec)
     rows.append([n,t,k,cut,sec,a,b])
 return rows
def write_bands(rows):
 with open('source/dense.csv','w',newline='')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow('panel time rank cut seconds top bottom'.split());w.writerows(rows)
def load():
 with open('source/dense.csv')as f:
  for row in csv.reader(f):
   if row[0]=='panel':continue
   n,t,k,cut,sec,a,b=row
   raw[n,t,int(k),int(cut),int(sec)]=(int(a),int(b))
def solve2(table,e=2.5,limit=None,convex=False,times=tt,absolute=False):
 # alpha = 1/amplitude, beta = -intercept/amplitude.
 lo,hi=bounds(table,e);m,n=lo.shape
 free=limit is None
 can_skip=(lo.max(1)<=hi.min(1)+1e-10)
 if absolute:can_skip &= lo.max(1)<=limit
 elif not free and limit<1:can_skip &= lo.max(1)<=1e-10
 pick=np.where(~can_skip)[0]
 r=len(pick);i,j=np.indices((r,n));i=i.ravel();j=j.ravel()
 rows=np.repeat(np.arange(r*n),3);cols=np.column_stack((j,n+i,n+r+i)).ravel()
 A=csr_matrix((np.column_stack((np.ones(len(i)),-hi[pick].ravel(),-np.ones(len(i)))).ravel(),(rows,cols)),shape=(r*n,n+2*r))
 B=csr_matrix((np.column_stack((-np.ones(len(i)),lo[pick].ravel(),np.ones(len(i)))).ravel(),(rows,cols)),shape=(r*n,n+2*r))
 from scipy.sparse import vstack,hstack,eye
 diff=np.diff(np.eye(n),axis=0)
 g=diff if not convex else np.vstack((diff,-np.diff(diff/np.diff(times)[:,None],axis=0)))
 mat=vstack([A,B,csr_matrix(np.pad(g,((0,0),(0,2*r))))])
 sb=[(1.,1.)]+[(0.,1.)]*(n-1)
 if free:sb[-1]=(0.,0.)
 bb=(None,None)if free else (-limit/(1-limit)if limit<1 else None,limit/(1+limit))
 if absolute:
  bb=(None,None)
  mat=vstack([mat]+[hstack([csr_matrix((r,n)),-limit*eye(r),s*eye(r)]) for s in [1,-1]])
 opts={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9}
 args=dict(A_ub=mat,b_ub=np.zeros(mat.shape[0]),bounds=sb+[(0,None)]*r+[bb]*r)
 res=linprog(np.zeros(n+2*r),**args,method='highs',options=opts)
 if not res.success and res.status!=2:
  # In an ambiguous numerical solve a nonnegative shared slack measures violation.
  args['A_ub']=hstack([mat,-np.r_[np.ones(2*r*n),np.zeros(mat.shape[0]-2*r*n)][:,None]])
  args['bounds'].append((0,None))
  res=linprog(np.r_[np.zeros(n+2*r),1.],**args,method='highs',options=opts)
  assert res.success,res.message
  if res.fun>1e-9:return None
 if not res.success:return None
 p=res.x[:n];c=lo.max(1);a=np.zeros(m)
 a[pick]=1/res.x[n:n+r];c[pick]=-a[pick]*res.x[n+r:n+2*r]
 if absolute:assert np.all(abs(c)<=limit+1e-5)
 elif not free:assert np.all(abs(c)<=limit*(a+c)+1e-5)
 assert (g@p).max()<1e-7
 return check(table,e,p,c,a)
def check(table,e,p,c,a):
 lo,hi=bounds(table,e);v=c[:,None]+a[:,None]*p[None,:]
 assert min(a)>=-1e-7 and min(p)>=-1e-7 and np.diff(p).max()<1e-7
 err=max(np.max(lo-v),np.max(v-hi))
 assert err<2e-5,err
 return dict(profile=p.tolist(),parameters={k:[float(b),float(z)]for k,b,z in zip(table,c,a)},residual=max(float(err),0))
def evaluate(table,e,p):
 lo,hi=bounds(table,e)
 i,j=np.triu_indices(len(p),k=1);d=p[i]-p[j]
 A=np.maximum(0,((lo[:,i]-hi[:,j])/d).max(1));B=((hi[:,i]-lo[:,j])/d).min(1)
 if (A>B+1e-7).any():return
 C=(lo-A[:,None]*p[None,:]).max(1)
 return check(table,e,p,C,A)
def exp_test(table,e=2.5):
 # Elementary 2D strip intersection. Each triple imposes bounds on w=(1-q**a)/(1-q**b).
 lo,hi=bounds(table,e);m,n=lo.shape
 I,J,K=np.array(list(combinations(range(n),3))).T
 A=J-I;B=K-I
 west=np.zeros(len(I));east=np.ones(len(I))
 for l,h in zip(lo,hi):
  for a,b in ((l[K]-l[I],h[J]-l[I]),(h[I]-h[K],h[I]-l[J])):
   # a*w <= b
   if np.any((a==0)&(b<0)):return dict(fits=False,reason='inconsistent strip')
   ab=b/np.where(a==0,1,a)
   west=np.maximum(west,np.where(a<0,ab,0));east=np.minimum(east,np.where(a>0,ab,1))
 impossible=(west>east+1e-10)|(east<A/B-1e-10)|(west>=1.)
 if impossible.any():
  k=int(impossible.argmax())
  return dict(fits=False,reason='triple',seconds=[tt[t]for t in (I[k],J[k],K[k])],lower=max(west[k],A[k]/B[k]),upper=east[k])
 # w decreases with q. A larger q helps all upper constraints.
 q0=0.;q1=1.
 for _ in range(45):
  q=(q0+q1)/2
  if np.max((1-q**A)/(1-q**B)-east)>0:q0=q
  else:q1=q
 qlow=q1
 q0=0.;q1=1.
 for _ in range(45):
  q=(q0+q1)/2
  if np.max(west-(1-q**A)/(1-q**B))>0:q1=q
  else:q0=q
 if qlow>q0+1e-10:
  q=(qlow+q0)/2;w=(1-q**A)/(1-q**B)
  a=int((w-east).argmax());b=int((west-w).argmax())
  return dict(fits=False,reason='incompatible triples',too_slow_or_equal=[tt[t]for t in (I[b],J[b],K[b])],too_fast_or_equal=[tt[t]for t in (I[a],J[a],K[a])],gaps=[float(w[a]-east[a]),float(west[b]-w[b])])
 p=((qlow+q0)/2)**np.arange(n);out=evaluate(table,e,p)
 assert out
 return dict(fits=True,witness=out)
def bisect(test,hi=2.5,steps=17):
 if test(0.)is not None:return [0.,0.]
 while test(hi)is None:
  hi*=2
  assert hi<4096
 lo=0.
 for _ in range(steps):
  m=(lo+hi)/2
  if test(m)is None:lo=m
  else:hi=m
 return [lo,hi]
def summary(table):
 lf=bisect(lambda e:solve2(table,e));lz=bisect(lambda e:solve2(table,e,0.))
 q=bisect(lambda d:solve2(table,2.5,d),1.,20)
 return dict(offset_pixels=lf,fixed_pixels=lz,relative=q,relative_witness=solve2(table,2.5,q[1]),offset_witness=solve2(table,lf[1]+1e-6),fixed_witness=solve2(table,lz[1]+1e-6,0.))

def delta(T,e,steps=17):
 if not solve2(T,e):return None
 return bisect(lambda d:solve2(T,e,d),1.,steps)
def state(T,e=2.5,measure=False):
 d=dict(fixed=bool(solve2(T,e,0.)),shift=bool(solve2(T,e)))
 if measure and d['shift']:d['relative']=delta(T,e)
 return d
def main():
 load()
 allT=get(labels,tt)
 results={'dense_times':tt,'sparse_times':ts,'groups':{},'checks':{},'variants':{},'alternatives':{}}
 for tag,s in [('sparse',ts),('dense',tt)]:
  T=get(labels,s);out=summary(T)
  ab=bisect(lambda d:solve2(T,2.5,d,absolute=True),240.,20)
  out.update(absolute=ab,absolute_witness=solve2(T,2.5,ab[1],absolute=True),ratio_gap=span(T))
  results[tag]=out
  print(tag,{k:v for k,v in out.items()if 'witness'not in k},flush=True)
 for k,pans in groups.items():
  v={}
  for key,s in [('sparse',ts),('dense',tt)]:
   T=get(pans,s)
   v[key]=state(T,measure=key=='dense')
   v[key]['transposed']=bool(solve2(get(pans,s,transpose=True)))
  results['groups'][k]=v
  print(k,v,flush=True)
 for cut,sec in variants:
  for e in [1.5,2.5,4.5,6.5]:
   v=state(get(labels,tt,cut=cut,sec=sec),e,measure=(cut,sec)==variants[0]or e==2.5)
   results['variants'][f'{cut}/{sec}/{e}']=v
 options={'start130':get(labels,[130]+tt),'start200':get(labels,tt[5:]),'top5':get(labels,tt,ks[:5]),
          'exclude_N':get(labels[1:],tt),'exclude_N_top5':get(labels[1:],tt,ks[:5]),'no_650':get(labels,[u for u in tt if u!=650]),
          'no_shared_times':get(labels,[u for u in tt if u not in [530,540,650,660,670,700]])}
 omit={k:list(row)for k,row in allT.items()}
 for k,times in [('P2.6',[650,700]),('P2.7',[650,700]),('L1.1',[530,540,650,660,670,700]),('L1.2',[530,540,650,660,670,700])]:
  for u in times:omit[k][tt.index(u)]=(0,1500)
 options['omit_shared_intervals']=omit
 for k,T in options.items():results['checks'][k]=state(T,measure=True)
 for k in ks:results['checks']['drop_rank_'+str(k)]=state(get(labels,tt,[u for u in ks if u!=k]))
 for t in tt:results['checks']['drop_time_'+str(t)]=state(get(labels,[u for u in tt if u!=t]))
 for i,k in product('123',ks):
  results['checks']['same_rank_'+i+'.'+str(k)]=state(get(['P'+i,'L'+i],tt,[k]))
 A=results['alternatives']
 A['linear']=bool(evaluate(allT,2.5,np.linspace(1.,0.,len(tt))))
 A['convex']=solve2(allT,2.5,convex=True)
 A['exponential']=exp_test(allT)
 A['exponential_error_grid']={str(e):exp_test(allT,e)['fits']for e in [0.,1.5,2.5,4.5,6.5]}
 Path('shape_results.json').write_text(json.dumps(results,indent=1,allow_nan=False)+'\n',encoding='utf-8')
 verify()
def verify():
 load();res=json.loads(Path('shape_results.json').read_bytes())
 for tag,s in [('sparse',ts),('dense',tt)]:
  T=get(labels,s);q=res[tag]
  for k in ['relative','absolute','offset','fixed','convex','exponential']:
   if k in ['convex','exponential']:
    if tag=='sparse':continue
    w=res['alternatives'][k];w=w['witness']if k=='exponential' else w
   else:w=q[k+'_witness']
   e=q[k+'_pixels'][1]+1e-6 if k in ['offset','fixed']else 2.5
   f=w['profile']
   assert all(-1e-8<=b<=a+1e-8 for a,b in zip(f,f[1:]))and abs(f[0]-1)<1e-8
   if k=='convex':assert min(np.diff(f,2))>=-1e-7
   if k=='exponential':assert max(abs(u-f[1]**j)for j,u in enumerate(f))<1e-8
   for name,vals in T.items():
    c,a=w['parameters'][name]
    assert a>=0 and len(vals)==len(f)
    if k=='relative':assert abs(c)<=q[k][1]*(c+a)+1e-5
    if k=='absolute':assert abs(c)<=q[k][1]+1e-5
    if k=='fixed':assert abs(c)<1e-6
    for (l,h),t in zip(vals,f):assert max(0,l-e)-2e-5<=c+a*t<=h+e+2e-5
  _,(slow,fast,i,j,u,v)=q['ratio_gap']
  assert i==0
  u=(T[slow][j][0]-2.5)/(T[slow][i][1]+2.5);v=(T[fast][j][1]+2.5)/(T[fast][i][0]-2.5)
  assert q['relative'][0]<(u-v)/(2-u-v)<=q['relative'][1]
 # Independent bounds for two additional optimizations, without calling a solver.
 slow=T['P1.2'];fast=T['N.1']
 a,b,c,d=slow[0][1],slow[-1][0],fast[0][0],fast[-1][1]
 fixed=(b*c-d*a)/(a+b+c+d)
 assert q['fixed_pixels'][0]<fixed<=q['fixed_pixels'][1]
 a,b,c,d=slow[1][1]+2.5,slow[40][0]-2.5,fast[1][0]-2.5,fast[40][1]+2.5
 absolute=(b*c-d*a)/(a-b+c-d)
 assert q['absolute'][0]<absolute<=q['absolute'][1] and min(a,b,c,d)>absolute
 assert (1-21/55)*(fast[0][0]-2.5)+(21/55)*(fast[-1][0]-2.5) > fast[21][1]+2.5+42.
 print('All interval constructions, four analytic bounds and the linear counterexample checked.')
if __name__=='__main__':
 if '--verify' in sys.argv:verify()
 elif '--read' in sys.argv:
  rows=extract_rows(Path(sys.argv[sys.argv.index('--read')+1]))
  with open('source/dense.csv')as f:reference=list(csv.reader(f))[1:]
  assert reference==[list(map(str,r))for r in rows]
  print('All four extractions match')
 else:main()
