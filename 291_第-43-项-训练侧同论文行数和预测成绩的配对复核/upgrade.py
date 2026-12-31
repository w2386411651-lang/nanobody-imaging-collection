from graph import *
from aggregate import find
from itertools import product
def partial(w,k):
 v=Q[k];i=min(v)
 p=[j for j in I if src[j]!=src[i]and w[src[j]]==w[src[i]]]
 if len(p)<len(v):return False
 return bool(find(v,p,len(v)))
def fee(Z,r=3):
 s=0
 for t in range(r):
  n=Counter((G[i],Z[src[i]][t])for i in I)
  b=[sum(n[k,a]-cap[k][a]for k in range(10,37))for a in range(3)]
  s+=sum(max(0,v-cap[k][a])for (k,a),v in n.items())
  s+=min(sum(max(0,j+int(a==Z[387][t])-int(a==h))for a,j in enumerate(b))for h in range(3)if h!=Z[387][t])
 return s
def design(z):
 for r in range(10):
  current=fee(z);best=current;wbest=z.copy()
  for g in groups:
   co={z[h]for h in H[g]}
   for c in sorted(set(product(range(3),repeat=3))-co-{z[g]}):
    w=z|{g:c};score=fee(w)
    if score<best and not any(partial(w,k)for k in Q):
     best=score;wbest=w
  if best==current:break
  z=wbest
 return z
def job():
 z={int(a[0]):tuple(map(int,a[1:]))for a in (x.split()for x in Path('tmp/op3.txt').read_text().splitlines())}
 aliases=[k for k in Q if partial(z,k)]
 print('baseline',aliases);GS=[src[min(Q[k])]for k in aliases]
 candidates=[]
 for codes in product(*(sorted(set(product(range(3),repeat=3))-{z[h]for h in H[g]})for g in GS)):
  w=z|dict(zip(GS,codes))
  if any(w[g]==w[h]for g in GS for h in H[g]):continue
  if any(partial(w,k)for k in Q):continue
  candidates.append((fee(w),w))
 print('options',len(candidates))
 w=design(min(candidates,key=lambda x:x[0])[1])
 print(fee(w))
 Path('tmp/strong3.txt').write_text(''.join(str(g)+' '+' '.join(map(str,v))+'\n'for g,v in w.items()))
if __name__=='__main__':job()
