"""Small certificates that do not require evaluating millions of assignments."""
from count import *
from solve import boundary
from collections import Counter
def check(k,Q,d,details=False):
 h,H=(1,F(5,2)) if k=='T32'else(2,None)
 X,B,U,pair,edge,R=instance(Q,h,d,H)
 n=len(X);m=3;order=tuple(range(m));L=list(permutations(order))
 idx={x[1]:i for i,x in enumerate(X)}
 common=B[:-n*(n-1)*m]
 if k=='T32':
  a,c,e=[idx[q]for q in [33,34,37]]
  pairs=[{a,c},{c,e}]
  tests=[(v,w,pair(a,c,v,order)+pair(e,c,w,order),v==(1,0,2)and w[1]==2)for v,w in product(L,repeat=2)]
  # for failure we don't need the rank-matching relaxation
  needed=common
 else:
  a,c=idx[4],idx[2];pairs=[{a,c}]
  tests=[(order,v,pair(a,c,order,v),v[2]==2)for v in L]
  # Any feasible solution passes these rank inequalities. Use the same three for every negative case.
  needed=common+[edge(idx[i],idx[j],u,v)for i,j,u,v in [(5,4,2,2),(2,9,2,2)]]
 extreme=[edge(i,j,R[i][-1],R[j][0]) for i,j in permutations(range(n),2) if {i,j} not in pairs]
 positive=[];negative=[];witness=[]
 for v,w,eq,yes in tests:
  if yes:
   pt=feasible(common+extreme+eq);positive.append(pt is not None)
  else:
   pt=feasible(needed+eq);negative.append(pt is not None)
  if pt and k=='T32':pt=pt[0],expand(Q)[1]
  if details:witness.append(dict(order=[v,w],expected=yes,pt=pt))
 return all(positive),any(negative),witness
def main():
 res={}
 for k in ['T32','P3_9']:
  Q=rows(get('panels')[k])
  ok,bad,cert=check(k,Q,F('.17'),True)
  assert ok and not bad,(k,ok,bad)
  # use a coarse, exact rational bracket as a guaranteed interval of applicability
  signed=[]
  for j in range(2):
   l,r=0,100000
   while r-l>1:
    m=(l+r)//2
    if check(k,Q,F(m,100000))[j]:r=m
    else:l=m
   signed.append((l,r))
  l=signed[0][1];r=signed[1][0]
  assert check(k,Q,F(l,100000))[0] and not check(k,Q,F(r,100000))[1]
  assert l<=17000<=r
  ratio=F(sum(u['expected']for u in cert),len(cert))
  print(k,ratio,l,r)
  z=next(v for t,v in get('counts').items()if t.startswith(k+' '))
  assert ratio==F(z['yes'],z['total'])
  res[k]=dict(guaranteed=[str(F(l,100000)),str(F(r,100000))],ratio=str(ratio),cases=cert)
 dump('short_proof',res)
if __name__=='__main__':main()
