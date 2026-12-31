"""Exact extrema for unrecorded study memberships. No assigned identities are output."""
from shared import *
def sums_new(seq,k):
 # Minimal / maximal unweighted sum of k nonempty group means.
 if k==0:
  assert not seq;return F(0),F(0)
 assert 0<k<=len(seq)
 s=sorted(seq)
 f=lambda v:F(sum(v[:k-1]))+average(v[k-1:])
 return f(s),f(s[::-1])
def attached(fixed,values,diag=None):
 m=len(values);mask=(1<<m)-1
 # Scaled integers for all possible denominators.
 L=math.lcm(*range(1,m+max(n for n,x in fixed)+1))
 f=[0]+[None]*mask;h=f.copy()
 totals=[0]*(mask+1)
 counts=[i.bit_count()for i in range(mask+1)]
 for j in range(1,mask+1):
  t=j&-j;totals[j]=totals[j^t]+values[t.bit_length()-1]
 for idx,(n,v)in enumerate(fixed):
  price=[(v+s)*(L//(n+i))for i,s in zip(counts,totals)]
  if idx==0:f=price;h=price;continue
  low=[];high=[]
  for a in range(mask+1):
   j=a;lo=f[a]+price[0];hi=h[a]+price[0]
   while j:
    k=a^j
    x=price[j]
    u=f[k]+x;y=h[k]+x
    if u<lo:lo=u
    if y>hi:hi=y
    j=(j-1)&a
   low.append(lo);high.append(hi)
  f,h=low,high
 lo=[None]*(m+1);hi=lo.copy();lo[0]=f[mask];hi[0]=h[mask]
 ext={}
 for a in range(mask):
  remain=sorted(values[i]for i in range(m)if not (1<<i)&a)
  length=len(remain);total=totals[mask^a];left=0;right=0
  for k in range(1,length+1):
   mult=L//(length-k+1)
   x=f[a]+L*left+mult*(total-left)
   y=h[a]+L*right+mult*(total-right)
   if lo[k]is None or x<lo[k]:lo[k]=x
   if hi[k]is None or y>hi[k]:hi[k]=y
   tag=(k,m-length)
   if tag not in ext:ext[tag]=(x,y)
   else:ext[tag]=(min(x,ext[tag][0]),max(y,ext[tag][1]))
   left+=remain[k-1];right+=remain[-k]
 if diag is not None:
  ext[0,m]=(lo[0],hi[0])
  for (k,j),(x,y)in sorted(ext.items()):
   diag.append((k,j,F(x,L*100*(len(fixed)+k)),F(y,L*100*(len(fixed)+k))))
 return [(F(a,L),F(b,L))for a,b in zip(lo,hi)]
def calc(a,b,lim2):
 delta=lambda g:[difference(t,a,b)for t in g]
 fixed=[(len(g),sum(delta(g)))for g in D.values()]
 base=sum(F(v,n)for n,v in fixed)
 blocks=[delta(U['U'+str(i)])for i in (1,2,3)]
 pool=sum(blocks,[])
 def row(mode,k,p,q):
  r=len(D)+k;l=p/(r*100);u=q/(r*100)
  return a,b,mode,k,r,l,u,str(l),str(u)
 yield row('doi',0,base,base)
 for mode in ('lab','separate','new'):
  v=[pool]if mode=='new'else blocks
  lim=[range(1,len(g)+1)if mode!='lab'or i==1 else [1]for i,g in enumerate(v)]
  ranges=defaultdict(list)
  for sizes in itertools.product(*lim):
   z=[sums_new(x,k)for x,k in zip(v,sizes)]
   ranges[sum(sizes)].append((base+sum(p for p,q in z),base+sum(q for p,q in z)))
  for k,opts in sorted(ranges.items()):
   yield row(mode,k,min(v for v,w in opts),max(w for v,w in opts))
 reports=[]
 for k,(lo,hi)in enumerate(attached(fixed,pool,reports)):yield row('attach',k,lo,hi)
 lim2.extend([(a,b,*s)for s in reports])
def run():
 result=[];lim2=[]
 for a,b in pairs:
  result.extend(calc(a,b,lim2))
  print(a,b,'done',flush=True)
 out('attachment','left right new_groups members_attached low high',lim2)
 out('partitions','left right assumption new_groups total_groups low high low_exact high_exact',result)
if __name__=='__main__':run()
