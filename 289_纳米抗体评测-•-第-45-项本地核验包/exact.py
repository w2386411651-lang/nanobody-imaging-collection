"""Local enumeration and exact convolution. Only fixed ranks are used."""
from common import *
from functools import lru_cache
from bisect import bisect_left,bisect_right
from math import lcm
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def local(rows,limit=7):
 edges=[(i,j,*V[i,j]) for i,j in scope(rows)if inner(i,j)]
 # Per-deletion count. Key is contributing papers, eligible pairs and twice the two score deltas.
 levels=[]
 for d in range(min(limit,len(rows))+1):
  h={}
  for drop in combinations(rows,d):
   u=set(drop);n=0;old=new=0
   for i,j,p,k,b in edges:
    if i not in u and j not in u:n+=1;old+=p-b;new+=k-b
   key=(int(n>0),n,old,new)
   if key not in h:h[key]=[0,drop]
   h[key][0]+=1
  levels.append(h)
 return levels
def val(s,weight,a):
 a0,n,old,new=s;v=(old,new,new-old)[a]
 return Fr(v,2*n) if n and weight=='papers' else Fr(v,2)
def bounds(tab,weight,a,low):
 # For identical d and denominator, all but the extremal numerator are dominated.
 q={(0,0):(Fr(0),())}
 for levels in tab:
  nxt={}
  for (d,n),(v,drop)in q.items():
   for j,h in levels.items():
    if d+j>7:continue
    for s,(_,r)in h.items():
     k=(d+j,n+s[int(weight=='pairs')]);t=v+val(s,weight,a)
     if k not in nxt or ((t<nxt[k][0])if low else (t>nxt[k][0])):nxt[k]=t,drop+r
  q=nxt
 assert all(n>0 for (d,n)in q)
 out={}
 for (d,n),(v,r)in q.items():
  x=v/n
  if d not in out or ((x<out[d][0])if low else (x>out[d][0])):out[d]=x,sorted(r)
 return out
def compact(tab,w):
 den=1
 if w=='papers':
  for block in tab:
   for h in block.values():
    for s in h:
     if s[1]:den=lcm(den,s[1])
 results=[]
 for block in tab:
  q={}
  for d,h in block.items():
   z=Counter()
   for (_,n,p,k),(m,_)in h.items():
    f=den//n if n and w=='papers'else 1
    z[p*f,k*f]+=m
   q[d]=z
  results.append(q)
 return results
def combine(blocks):
 cur={0:Counter({(0,0):1})}
 for block in blocks:
  y=defaultdict(Counter)
  for d,h in cur.items():
   for j,b in block.items():
    if d+j<=7:
     out=y[d+j]
     for (s,t),v in h.items():
      for (p,k),m in b.items():out[s+p,t+k]+=v*m
  cur=y
 return cur
def signs(tab,w):
 # Separate two blocks and join only at permitted total deletions. No random draws.
 blocks=compact(tab,w)
 left={5,11,14}
 A=combine([v for i,v in enumerate(blocks)if i in left])
 B=combine([v for i,v in enumerate(blocks)if i not in left])
 ans={}
 for d,a in A.items():
  for j,b in B.items():
   if d+j>7:continue
   freq=ans.setdefault(d+j,[0]*9)
   right=[(-u,-v,n)for (u,v),n in b.items()]
   for (s,t),m in a.items():
    for u,v,n in right:
     p=0 if s<u else 3 if s==u else 6
     k=0 if t<v else 1 if t==v else 2
     freq[p+k]+=m*n
 return ans
def run():
 src=table(U);levels=[dict(enumerate(local(v)))for v in src.values()]
 locked=[{len(set(v)-set(s76)):a[len(set(v)-set(s76))]}for v,a in zip(src.values(),levels)]
 tot=1
 for v in src.values():tot*=comb(len(v),len(set(v)-set(s76)))
 cross=[];ext=[]
 for scopeid,T in [('any',levels),('locked',locked)]:
  for weight in ['papers','pairs']:
   for a,name in enumerate(['pos_minus_bay','key_minus_bay','key_minus_pos']):
    for low in (True,False):
     for n,(v,rows) in sorted(bounds(T,weight,a,low).items()):
      ext.append([scopeid,weight,name,83-n,'min'if low else 'max',str(v),pp(v),' '.join(map(str,rows))])
   for d,f in sorted(signs(T,weight).items()):
    count=comb(83,d)if scopeid=='any'else tot
    assert sum(f)==count
    cross.append([scopeid,weight,83-d,count,*f])
    if d>=6:print(cross[-1],flush=True)
 output('endpoints','scope weight contrast keep endpoint exact_fraction pp dropped',ext)
 output('signs','scope weight keep count neg_neg neg_tie neg_pos tie_neg tie_tie tie_pos pos_neg pos_tie pos_pos',cross)
if __name__=='__main__':run()
