"""Proof over all binary reference choices, with shared labels and exact integer optimization."""
import gzip,math,itertools,sys,csv,json,hashlib,time
from decimal import Decimal as D, getcontext
from pathlib import Path
from collections import defaultdict,Counter
from functools import lru_cache
getcontext().prec=65
if not __debug__:raise RuntimeError("Assertions required")
src=Path('source/numbers.json.gz')
assert hashlib.sha256(src.read_bytes()).hexdigest()=='e58f51bcadfa46733c1c5c7db07cfc12afc076317cd945494880bf872719ed1c'
data=json.loads(gzip.decompress(src.read_bytes()),parse_float=D)
P,F,Y,T,I,N=[data[k]for k in ['P','F','Y','T','ix','names']]
M=56
S=10**15
def sgn(x):return int(x>0)-int(x<0)
def rank(y):
 a=Counter(y);d={};q=-len(y)
 for k,v in sorted(a.items()):
  d[k]=q+v;q+=2*v
 return [d[k]for k in y]
def norm(v):return sum(t*t for t in v)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def quant(n,d):
 # scaled coefficient with error at most one, toward zero
 return sgn(n)*math.isqrt((S*n)**2//d)
def inc(d,k,a):
 d[k]=d.get(k,0)+a
def ceil(n,d):return -((-n)//d)
def make(K):
 idx={i:k for k,i in enumerate(I[:K])}
 scores=[{():0}for _ in range(M)]
 errors=[0]*M
 Q=10**21
 mae=[{():0}for _ in range(M)]
 def exact(x):
  v=x*Q;assert v==int(v)
  return int(v)
 L=213*214
 diag=[]
 for s in range(3):
  for f in range(3):
   b=[j for j in range(640)if F[s][j]==f]
   y=[Y[j]for j in b];h={j:idx[i]for j,i in enumerate(b)if i in idx}
   z=[T[h[j]]if j in h else y[j]for j in range(len(b))]
   u=rank(y);d=norm(u);assert d>0 and L%len(b)==0
   singles={};qds={}
   # Twice-centered rank = sum of signs; each pair depends on at most two bits.
   for i,k in h.items():
    a=list(y);a[i]=z[i]
    v=rank(a);singles[(k,)]=([t-r for t,r in zip(v,u)],norm(v)-d)
   # Norm = n(n^2-1)/3 - sum_t (count_t^3-count_t)/3.
   # Each possible value is reachable by at most two variable records in these folds.
   occ=Counter([x for i in h for x in (y[i],z[i])]);assert max(occ.values())<=2
   for i,j in itertools.combinations(h,2):
    k,l=h[i],h[j];a=list(y);a[i]=z[i];a[j]=z[j]
    v=rank(a)
    coef=sgn(z[i]-z[j])-sgn(z[i]-y[j])-sgn(y[i]-z[j])+sgn(y[i]-y[j])
    dd=norm(v)-d-singles[k,][1]-singles[l,][1]
    if coef or dd:qds[tuple(sorted((k,l)))]=(i,j,coef,dd)
   dd={a:v[-1]for a,v in {**singles,**qds}.items()}
   B=sum(map(abs,dd.values()));assert 10*B<=d
   diag.append([s,f,len(h),d,B,len(qds),max(occ.values())])
   for m in range(M):
    x=[P[m][s][j]for j in b];r=rank(x);e=norm(r)*d;assert e>0
    A=quant(dot(r,u),e);inc(scores[m],(),A)
    dif={a:quant(dot(r,v),e)for a,(v,_)in singles.items()}
    dif.update({a:quant((r[i]-r[j])*c,e)for a,(i,j,c,_)in qds.items()})
    for k,v in dif.items():inc(scores[m],k,v-(A*dd[k]//(2*d)))
    U=sum(map(abs,dif.values()))+len(dif)
    # Rounding for constant, coefficients and linear denominator term.
    errors[m]+=3+2*len(dif)+ceil(U*B,2*d)+ceil(S*B*B,d*d)
    weight=L//len(b)
    inc(mae[m],(),sum(exact(abs(a-c))for a,c in zip(x,y))*weight)
    for i,k in h.items():inc(mae[m],(k,),exact(abs(x[i]-z[i])-abs(x[i]-y[i]))*weight)
 return scores,errors,mae,9*L*Q,diag
def diff(a,b):
 assert a.keys()==b.keys()
 return {k:a[k]-b[k]for k in a}
def value(c,w):return sum(v for k,v in c.items()if all(w>>j&1 for j in k))
def graph(c,K):
 g=[set()for _ in range(K)]
 for k in c:
  if len(k)==2:
   i,j=k;g[i].add(j);g[j].add(i)
 out=[]
 while len(out)<K:
  i=min((j for j in range(K)if g[j]is not None),key=lambda j:len(g[j]))
  out.append(i)
  for j in g[i]:g[j]=(g[j]|g[i])-{i,j}
  g[i]=None
 return out
def tables(c,K):
 order=graph(c,K);ix={i:j for j,i in enumerate(order)}
 keys={k:k for k in c if k}
 levels=[]
 for i in order:
  drop=[k for k,g in keys.items()if i in g]
  rest=tuple(sorted(set(j for k in drop for j in keys[k])-{i}))
  h={v:j+1 for j,v in enumerate(rest)};h[i]=0
  def sub(a,t):return sum(((a>>h[j])&1)<<u for u,j in enumerate(t))
  ops=[]
  for a in range(2<<len(rest)):
   ops.append([(k,sub(a,keys[k]))for k in drop])
  step=len(levels);levels.append((i,rest,ops))
  for k in drop:del keys[k]
  keys[step]=rest
 return levels,[i for i in keys]
def optimize(c,plan,sg):
 # min of sg*polynomial with a witness bitset
 q={k:[(0,0)]*((1<<len(k))-1)+[(sg*v,0)]for k,v in c.items()if k}
 for step,(i,rest,ops)in enumerate(plan[0]):
  v=[]
  for a,terms in enumerate(ops):
   t=0;w=(a&1)<<i
   for k,b in terms:
    l,r=q[k][b];t+=l;w|=r
   if a&1:v[-1]=min(v[-1],(t,w))
   else:v.append((t,w))
  q[step]=v
 t=c[()];w=0
 for k in plan[1]:
  l,r=q[k][0];t+=sg*l;w|=r
 assert t==value(c,w)
 return t,w
def run(K):
 a,e,m,U,diag=make(K);plan=tables(a[0],K)
 print('K',K,'edges,width',sum(len(k)==2 for k in a[0]),max(len(z[1])for z in plan[0]),'max error',max(e)/(9*S),flush=True)
 print(diag,flush=True)
 rows=[]
 for metric,V,Tscale in [('rho',a,9*S),('mae',m,U)]:
  cnt=Counter();danger=[]
  for i,j in itertools.combinations(range(M),2):
   c=diff(V[i],V[j]);err=(e[i]+e[j])if metric=='rho'else 0
   if metric=='rho':lo,l=optimize(c,plan,1);hi,h=optimize(c,plan,-1)
   else:
    h=sum(1<<k[0]for k,v in c.items()if k and v>0)
    l=h^((1<<K)-1);lo=value(c,l);hi=value(c,h)
   before=c[()];after=sum(c.values())
   assert min(abs(before),abs(after))>err
   assert lo<=min(before,after)<=max(before,after)<=hi
   status='fixed' if lo>err or hi< -err else 'both'if lo< -err and hi>err else 'open'
   cnt[status]+=1
   if status=='both' and before*after>0:cnt['interior_only']+=1
   if status!='fixed':danger.append((N[i],N[j],lo/Tscale,hi/Tscale))
   rows.append([K,metric,i,j,N[i],N[j],before,after,lo,hi,err,Tscale,l,h,status])
  print(metric,cnt,'examples',danger[:2],flush=True)
  print([x for x in danger if 'SVR/esm1b'in x[:2]],flush=True)
 with open('limits'+str(K)+'.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow('K metric i j A B start end approx_min approx_max error scale mask_min mask_max status'.split());w.writerows(rows)
 Path('details'+str(K)+'.json').write_text(json.dumps(dict(error=e,folds=diag,order=[v[0]for v in plan[0]],width=max(len(z[1])for z in plan[0]))),encoding='utf8')
if __name__=='__main__':
 for K in [47,53]:run(K)
