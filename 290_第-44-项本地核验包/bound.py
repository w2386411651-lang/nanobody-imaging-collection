"""Integer relaxation by exact small layer blocks with a price on one fold."""
from lower import *
from functools import lru_cache
Z1=(10,11,16,17,18,19,21,22,23,24,26,32,33,36)
Z2=(12,13,14,15,20,25,29,30,31)
Z3=tuple(range(10));Z4=tuple(sorted(set(H)-set(Z1+Z2+Z3)))
def block(m,L,fix,j,u,v):
 # With only this set of layers retained, minimize v * excess + u * rows in fold j.
 z=hist(m);L=set(L);order=sorted((a for a in z if a not in fix and len(set(z[a])&L)>1),key=lambda a:-sum(z[a][g]for g in L))
 vec={a:[(g,z[a][g])for g in L if z[a][g]]for a in order}
 @lru_cache(None)
 def cell(g,n,t):
  if n<0:
   return v*sum(max(0,t[k]-Q[g,k])for k in T)+u*t[j]
  r=W[g][n]
  return min(cell(g,n-1,tuple(t[d]+(d==f)*r for d in T)) for f in T)
 a={g:[sum(z[i][g]for i,k in fix.items()if k==f)for f in T]for g in L}
 W={g:[z[i][g]for i in z if i not in order and i not in fix and z[i][g]]+[z[i][g]for i in reversed(order)if z[i][g]]for g in L}
 nn={g:len(W[g])-1 for g in L}
 lo={g:cell(g,nn[g],tuple(a[g]))for g in L}
 best=10**9
 def walk(d,val):
  nonlocal best
  if val>=best:return
  if d==len(order):best=val;return
  changes=vec[order[d]]
  old={g:lo[g]for g,r in changes}
  val-=sum(old.values())
  for g,r in changes:nn[g]-=1
  for f in T:
   t=val
   for g,r in changes:
    a[g][f]+=r;lo[g]=cell(g,nn[g],tuple(a[g]));t+=lo[g]
   if t<best:walk(d+1,t)
   for g,r in changes:a[g][f]-=r
  for g,r in changes:nn[g]+=1;lo[g]=old[g]
 walk(0,sum(lo.values()))
 cell.cache_clear()
 return best
def price(m,j,u,v):
 fix={1:j}
 b=[block(m,L,fix,j,u,v)for L in (Z1,Z2,Z3,Z4)]
 return b,(sum(b)-cap(m)[j]*u+v-1)//v

if __name__=='__main__':
 out=[];witness=[]
 for m in modes:
  q=cap(m);hi=components(m);d=read('split_'+m)
  ref={i:k for k,a in hi.items()for i in a}
  x={int(e['row']):int(e['fold'])for e in d}
  assert len(d)==640 and set(x)==set(U) and all(ref[int(e['row'])]==int(e['component'])for e in d)
  assert all(len({x[i]for i in v})==1 for v in hi.values())
  assert tuple(Counter(x.values())[f] for f in T)==q
  C=Counter((G[i],x[i])for i in U)
  val=sum(max(0,C[t]-Q[t])for t in C)
  u,v={'labels':(0,1),'study':(1,5)}.get(m,(1,1))
  assert len(hi[1])==q[0] or max(map(len,hi.values()))<=214
  bs=[]
  for j in T:
   if q[j]<len(hi[1]):continue
   L,r=price(m,j,u,v);bs.append(r)
   out.append([m,j,u,v,*L,q[j],r])
  assert min(bs)==val
  witness.append([m,len(hi),len(hi[1]),*q,sum(losses(m)),min(bs),val])
  print(witness[-1])
 save('bounds','mode big_fold u v A B C D limit lower',out)
 save('optimum','mode groups largest cap0 cap1 cap2 single_layer_bound lower achieved',witness)
