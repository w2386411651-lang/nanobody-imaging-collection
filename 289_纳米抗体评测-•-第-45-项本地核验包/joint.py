from exact import local,combine
from common import *
from math import lcm
def compact2(tab):
 L=lcm(*(n for block in tab for h in block.values()for _,n,_,_ in h if n))
 out=[]
 for block in tab:
  b={}
  for d,h in block.items():
   a=Counter()
   for (_,n,p,k),(m,r)in h.items():a[L*k//n if n else 0,k]+=m
   b[d]=a
  out.append(b)
 return out,L
def join(tab,N=83):
 data,L=compact2(tab)
 left={5,11,14}
 A=combine([v for i,v in enumerate(data)if i in left])
 B=combine([v for i,v in enumerate(data)if i not in left])
 freq=defaultdict(lambda:[0]*9)
 for j,h in A.items():
  for g,v in B.items():
   if j+g>7:continue
   b=freq[j+g]
   for (x,y),m in h.items():
    for (p,k),a in v.items():b[(1+sign(x+p))*3+1+sign(y+k)]+=m*a
 for j in sorted(freq):assert sum(freq[j])==comb(N,j)
 return [[N-j,comb(N,j),*freq[j]]for j in sorted(freq)]
def optimize(points):
 # Input pairs of differences (paper,pair). Prune strictly dominated ordinates.
 pts=[];ymin=Fr(2)
 for x,y,r in sorted(points):
  if y<ymin:pts.append((x,y,r));ymin=y
 lower,upper=Fr(0),Fr(1);ok=True
 for x,y,r in pts:
  if x>y:lower=max(lower,-y/(x-y))
  elif x<y:upper=min(upper,y/(y-x))
  elif y<=0:ok=False
 def evaluate(z):
  return min((x*z+y*(1-z),r)for x,y,r in pts)
 ok=ok and lower<upper
 candidates={Fr(0),Fr(1)}
 for (x,y,_),(a,b,_)in combinations(pts,2):
  gap=(x-y)-(a-b)
  if gap and 0<(b-y)/gap<1:candidates.add((b-y)/gap)
 best,z=max((evaluate(v)[0],v)for v in candidates)
 half=evaluate(Fr(1,2))[0]
 winners=[r for x,y,r in pts if x*z+y*(1-z)==best]
 return [str(half),pp(half),str(lower)if ok else '',str(upper)if ok else '',int(evaluate(Fr(0))[0]>0),int(evaluate(Fr(1))[0]>0),str(z),str(best),pp(best),winners[0],winners[-1]],pts

def frontier(tab,maxd,N=83,prefix=''):
 # For fixed d, active sources and pairs, keep only points not dominated from below.
 _,L=compact2(tab);states={(0,0,0):{0:(0,())}}
 for block in tab:
  mini={}
  for d,h in block.items():
   for (a,n,_,k),(_,r) in h.items():
    key=d,a,n
    if key not in mini or k<mini[key][0]:mini[key]=(k,r)
  nxt=defaultdict(dict)
  for (d0,a0,n0),z in states.items():
   for (d,a,n),(k,r)in mini.items():
    if d+d0>maxd:continue
    out=nxt[d0+d,a0+a,n0+n];y=L*k//n if n else 0
    for k0,(v0,r0)in z.items():
     if k+k0 not in out or v0+y<out[k+k0][0]:out[k+k0]=(v0+y,r0+r)
  states={}
  for key,z in nxt.items():
   best=None;s={}
   for k,(v,t)in sorted(z.items()):
    if best is None or v<best:s[k]=(v,t);best=v
   states[key]=s
 fin={};P=defaultdict(list)
 for (d,a,n),z in states.items():
  assert a>0 and n>0
  for k,(v,t)in z.items():
   x,y=Fr(v,2*a*L),Fr(k,2*n)
   P[d].append((x,y," ".join(map(str,sorted(t)))))
   if d not in fin or max(x,y)<fin[d][0]:fin[d]=max(x,y),x,y,' '.join(map(str,sorted(t)))
 mix=[];po=[]
 for d,v in sorted(P.items()):
  c,h=optimize(v);mix.append([N-d,*c]);po.extend([[N-d,str(x),str(y),pp(x),pp(y),r]for x,y,r in h])
 output(prefix+"mixture","keep half_exact half_pp low_boundary high_boundary zero_ok one_ok best_lambda best_exact best_pp drop1 drop2",mix)
 output(prefix+"frontier","keep papers pairs papers_pp pairs_pp dropped",po)
 return [[N-d,str(z),pp(z),str(x),pp(x),str(y),pp(y),t]for d,(z,x,y,t)in sorted(fin.items())]
if __name__=='__main__':
 tab=[dict(enumerate(local(v)))for v in table(U).values()]
 c=join(tab);print(c[-2:],flush=True)
 output('joint','keep count neg_neg neg_tie neg_pos tie_neg tie_tie tie_pos pos_neg pos_tie pos_pos',c)
 a=frontier([dict(enumerate(local(v,9)))for v in table(U).values()],9);print(a[-3:],flush=True)
 output('minimax','keep max_exact max_pp papers_exact papers_pp pairs_exact pairs_pp dropped',a)
 tab=[dict(enumerate(local(v)))for v in table(s64).values()]
 c=join(tab,64)
 output('strict_joint','keep count neg_neg neg_tie neg_pos tie_neg tie_tie tie_pos pos_neg pos_tie pos_pos',c)
 a=frontier([dict(enumerate(local(v,9)))for v in table(s64).values()],9,64,'strict_')
 output('strict_minimax','keep max_exact max_pp papers_exact papers_pp pairs_exact pairs_pp dropped',a)
