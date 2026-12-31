from membership import *
from itertools import combinations
groups=sorted(set(src.values()))
V={g:[i for i in I if src[i]==g]for g in groups}
allcodes={g:set(F[i]for i in V[g])for g in groups}
H={g:{h for h in groups if g!=h and allcodes[g]&allcodes[h]}for g in groups}
def clique():
 best=[]
 def go(s,c):
  nonlocal best
  if len(s)>len(best):best=s
  while len(s)+len(c)>len(best):
   v=max(c,key=lambda h:len(H[h]&c))
   c.remove(v);go(s+[v],c&H[v])
 go([],set(groups))
 return best
if __name__=='__main__':print('clique',clique())
