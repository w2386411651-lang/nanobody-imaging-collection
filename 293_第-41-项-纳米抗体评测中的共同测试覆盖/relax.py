"""Relax which folds receive surplus rows. Pure metadata; test all one-swap moves touching the uncovered block."""
from protect import *
from fractions import Fraction as Q
def run():
 old,s,idx,caps=load()
 f=[tuple(int(r[v])for v in 'abc')for r in read('protected')]
 blind=make(idx,caps)[0];D=papers()
 target=[max(quality(old,a)[0],(choose(len(a))+1)//2) for _,a in D]
 candidates=D[44][1]
 assert all(s[i]in (34,35)for i in candidates)
 assert sum(c[1]!=c[2]for c in caps)==12
 def admissible(h,g):
  codes=[h[i]for i in idx[g]]
  return all(max(col.count(v)for v in range(3))-min(col.count(v)for v in range(3))<=1 for col in zip(*codes))and spectrum(codes)[0]==choose(len(codes))-limit(len(codes))
 def cost(h):
  return sum(sum(abs(sum(h[i][u]==v for i in a)-caps[g][v])for v in range(3))//2 for u in range(3)for g,a in enumerate(idx))
 def scores(h):return [quality(h,a)for k,a in D]
 moves=[]
 for i in candidates:
  for j in range(len(f)):
   if s[i]==s[j]or f[i]==f[j]:continue
   h=f[:];h[i],h[j]=f[j],f[i]
   if not all(admissible(h,g)for g in (s[i],s[j])):continue
   if quality(h,candidates)[0]<2:continue
   v=scores(h)
   if any(u<t for (u,_),t in zip(v,target)):continue
   moves.append((cost(h),-sum(u for u,z in v),sum(z for u,z in v),i,j))
 assert moves;print(len(moves),'moves',sorted(moves)[:4])
 c,_,_,i,j=min(moves);assert c==4
 h=f[:];h[i],h[j]=f[j],f[i]
 assert all(admissible(h,g)for g in range(len(idx))) and Counter(h)==Counter(f)
 v=scores(h)
 assert sum(a!=b for a,b in zip(h,f))==2
 assert sum(x!=y for a,b in zip(h,f)for x,y in zip(a,b))==4
 print('swapped',i+1,j+1,'quota cost',c)
 write('relaxed','row a b c',[(k+1,*a)for k,a in enumerate(h)])
 report=[]
 for tag,w in [('original',old),('blind',blind),('protected',f),('relaxed',h)]:
  a=scores(w);ss=[Q(u,choose(len(q)))for (u,_),(_,q)in zip(a,D)]
  z=[tag,cost(w),*spectrum(w)[:4],sum(u for u,_ in a),sum(t for _,t in a),float(sum(ss)/len(ss)),float(min(ss)),sum(u==0 for u in ss),sum(u>quality(old,q)[0]for (u,t),(_,q)in zip(a,D))]
  print(z)
  report.append(z)
 write('schemes','design cost zero one two three group_covered group_triple group_mean group_min group_empty improved',report)
 write('paper_summary','block doi method pairs original blind protected relaxed',[[k+1,*b,choose(len(a)),*[quality(w,a)[0] for w in [old,blind,f,h]]]for k,(b,a)in enumerate(D)])
if __name__=='__main__':run()
