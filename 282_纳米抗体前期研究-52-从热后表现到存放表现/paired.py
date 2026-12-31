"""Sharp difference of two losses for ONE set of latent marker centers."""
from orders import *
def max_diff(block,first,base,e,pad=Q(0)):
 # pad is additional percentage points per mark at nominal axis, expressed in pixels here
 z,top,l,h=axis(block[0][0]);r=e+pad*(z-top)/(h-l)
 g=[{k:(a-r,b+r)for k,(a,b)in D[u].items()}for u in block]
 def active(d):return tuple(k for k in base if k in d)
 def loss(d,o):
  return max([Q(0)]+[d[b]-d[a]for a,b in itertools.combinations(o,2)if a in d and b in d])
 t0=max([Q(0)]+[d[b][0]-d[a][1]for d in g for a,b in itertools.combinations(active(d),2)])
 def fill(d,t,lock):
  lo={a:lock.get(a,d[a][0])for a in active(d)}
  y={a:max([lo[a]]+[lo[b]-t for b in active(d)if base.index(b)>base.index(a)])for a in lo}
  assert all(d[a][0]<=v<=d[a][1]for a,v in y.items()) and all(y[a]==v for a,v in lock.items())
  assert loss(y,base)<=t
  return y
 best,j,fix,tb=-t0,0,{},t0
 for i,d in enumerate(g):
  for a,b in itertools.combinations([k for k in first if k in d],2):
   lower=d[a][0];upper=d[b][1]
   left=min([upper]+[d[c][1] for c in active(d)if base.index(c)<base.index(b)])
   right=max([lower]+[d[c][0] for c in active(d)if base.index(c)>base.index(a)])
   for t in (t0,max(t0,upper-left),max(t0,right-lower)):
    ya=max(lower,right-t);yb=min(upper,left+t)
    if base.index(a)<base.index(b):yb=min(yb,ya+t)
    if yb-ya-t>best:best,j,fix,tb=yb-ya-t,i,{a:ya,b:yb},t
 ys=[fill(d,tb,fix if j==i else {})for i,d in enumerate(g)]
 assert max(loss(y,first)for y in ys)-max(loss(y,base)for y in ys)==best
 fac=(h-l)/(z-top+(-2 if best>0 else 2)*e)/2
 return best*fac,ys
def run():
 rs=[];ws=[]
 for nm in ['F','F_clear','F_strict','J','J_no10','J_clear']:
  b=cases[nm];base=Tm if nm[0]=='F'else jt
  for title,o in roles(nm[0])[1:]:
   for e in [0,1,2,3,5,10,20]:
    for pad in ([0,Q('0.25'),Q('0.5'),1,2,3,4,5,7,10]if e==2 else [0]):
     v,y=max_diff(b,o,base,e,pad);w,z=max_diff(b,base,o,e,pad)
     assert -w<=v
     rs.append((nm,title,e,dec(pad),dec(-w),dec(v),str(-w),str(v)))
     if e==2 and not pad:
      for typ,S in [('low',z),('high',y)]:
       for (p,i),d in zip(b,S):
        for k,x in d.items():ws.append((nm,title,typ,i,k,str(x)))
 put('paired.csv','case model px add_pp_nominal low high low_exact high_exact',rs)
 put('witnesses.csv','case model bound pos series y_exact',ws)
if __name__=='__main__':run()
