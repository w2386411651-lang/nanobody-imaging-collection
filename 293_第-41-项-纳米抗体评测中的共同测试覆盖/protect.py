"""Explore swaps with source/method membership; no outcomes read."""
from cover import *
def papers():
 d=defaultdict(list)
 for x in read('source/papers'):d[x['doi'],x['method']].append(int(x['row'])-1)
 return [(k,a)for k,a in sorted(d.items(),key=lambda kv:min(kv[1]))if len(a)>1]
def hit(f,i,j):
 a,b=f[i],f[j]
 return int(a[0]==b[0])+int(a[1]==b[1])+int(a[2]==b[2])
def quality(f,a):
 s=spectrum([f[i]for i in a])
 return choose(len(a))-s[0],s[3]
def protect():
 old,strata,idx,caps=load();blind=make(idx,caps)[0]
 papers0=papers();blocks=[a for k,a in papers0]
 n=len(blocks);assert n==47
 counts=[choose(len(a))for a in blocks]
 oldm=[quality(old,a)[0]for a in blocks]
 blindm=[quality(blind,a)for a in blocks]
 src=[n]*len(blind)
 for b,a in enumerate(blocks):
  for i in a:src[i]=b
 # Per-pair impossibility using only stratum counts.
 def possible(i,j):
  g,h=strata[i],strata[j]
  return any(caps[g][c] and caps[h][c]>=1+(g==h) for c in range(3))
 ub=[sum(possible(i,j)for i,j in combinations(a,2))for a in blocks]
 assert sum(t>0 for t in ub)==46
 from fractions import Fraction as Q
 worst=min(Q(v,c)for v,c in zip(ub,counts)if v)
 print('Upper on worst non-forced group',worst)
 target=[max(o,math.ceil(c*worst) if u else 0)for u,c,o in zip(ub,counts,oldm)]+[0]
 assert all(u>=v for u,v in zip(ub,target))
 cap=sum(z[1]for z in blindm)
 # Lexicographic feasibility search. A single legal example certifies feasibility.
 f=blind[:];r=Random(12029);owns=blocks+[[]]
 hitc=[v[0]for v in blindm]+[0];trip=cap
 def excess(x,c):return max(target[x]-c,0)
 debt=sum(excess(x,c)for x,c in enumerate(hitc))
 step=0;track=[]
 while debt or trip>cap:
  step+=1;assert step<=30000
  bad=[x for x,c in enumerate(hitc)if excess(x,c)]
  candidates=blocks[r.choice(bad)]if bad else r.choice(blocks)
  opts=[]
  for i in candidates:
   x=src[i]
   for j in idx[strata[i]]:
    y=src[j]
    if y==x or f[i]==f[j]:continue
    def gain(z,p,q):
     a=t=0
     for l in owns[z]:
      if l==p:continue
      u=hit(f,p,l);v=hit(f,q,l);a+=(v!=0)-(u!=0);t+=(v==3)-(u==3)
     return a,t
    dx,tx=gain(x,i,j);dy,ty=gain(y,j,i)
    h=debt+excess(x,hitc[x]+dx)+excess(y,hitc[y]+dy)-excess(x,hitc[x])-excess(y,hitc[y])
    t=trip+tx+ty
    opts.append(((h,max(0,t-cap),-dx-dy,t,r.random()),i,j,dx,dy))
  if not opts:continue
  (h,_,_,t,_),i,j,dx,dy=min(opts)
  if h>debt and r.random()>.02:continue
  hitc[src[i]]+=dx;hitc[src[j]]+=dy
  debt,trip=h,t;f[i],f[j]=f[j],f[i]
  track.append([i+1,j+1,strata[i],debt,trip])
 assert all(Counter(f[i]for i in a)==Counter(blind[i]for i in a)for a in idx)
 assert [quality(f,a)[0]for a in blocks]==hitc[:n]
 assert sum(quality(f,a)[1]for a in blocks)==trip<=cap
 write('protected','row a b c',[(i+1,*v)for i,v in enumerate(f)])
 write('swaps','row1 row2 stratum outstanding triple',track)
 rows=[]
 for b,((doi,method),a) in enumerate(papers0):
  rows.append([b+1,doi,method,len(a),counts[b],ub[b],target[b],*quality(old,a),*blindm[b],*quality(f,a),' '.join(str(i+1)for i in a)])
 write('coverage','block doi method n pairs possible goal old old3 blind blind3 protected protected3 rows',rows)
 print('swaps',len(track),'steps',step)
 for fold in [old,blind,f]:
  a=[quality(fold,v)for v in blocks]
  print(sum(u for u,t in a),sum(t for u,t in a),sum(u==0 for u,t in a),sum(u/c for (u,t),c in zip(a,counts))/len(a),min(u/c for (u,t),c in zip(a,counts)if u))
 print('upper entries',[(b+1,c,u)for b,(c,u)in enumerate(zip(counts,ub))if c!=u])
if __name__=='__main__':protect()
