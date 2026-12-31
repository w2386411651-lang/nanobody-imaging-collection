"""Check all 16 Gram solutions against the h=1 polynomial, then bound each global argmax."""
from branches import *
def run():
 R=data()['X8'];Z,match,gap=branches(R);s=get('branch_seeds')['items']
 z,P,T=modulus(supplement(R)['summary']);n=len(z)
 assert min(abs((a[0]*a[1].conjugate()-b[0]*b[1].conjugate()).real)for a,b in combinations(Z.values(),2))>24
 out={};rows=[]
 for k,V in Z.items():
  model=Profile(R,V)
  # check all 2n-1 coefficients directly by complex convolution
  c=[sum(f(p[j])*v for p,v in zip(P,V))for j in range(n)]
  for j,t in enumerate(T):
   v=sum(c[i]*c[j-i].conjugate() for i in range(n)if 0<=j-i<n)
   assert v.real.overlaps(f(t)) and v.imag.contains(0)
  b=solve(model,s[k]['seed'],tol=1e-9,maxnodes=30000)
  assert b['positive'] and b['h']==[2.,2.]and not b['cap']
  d=(V[0]*V[1].conjugate()).real
  q=round(float(d.mid()))
  assert abs(d-q)<A('.5')
  rows.append([k,q,*b['K'],int(k==match)])
  out[k]=dict(**b,rounded=q)
  model.grid.cache_clear()
 rows.sort(key=lambda u:u[2])
 minsep=min(F(b[2])-F(a[3])for a,b in zip(rows,rows[1:]))
 assert minsep>0 and len(set(r[1]for r in rows))==16
 print('global K minsep',float(minsep),rows[0],rows[-1],match)
 dump('branch_bounds',dict(original=match,gap_above=24,items=out))
 write('branch_bounds','branch rounded_G12 Klow_nM Khigh_nM matches',rows)
if __name__=='__main__':run()
