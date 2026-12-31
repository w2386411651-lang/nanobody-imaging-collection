"""A direct hand-checkable certificate, using only intervals of real numbers."""
from reader import *
from solve import rows,expand
from itertools import permutations
def main():
 P=get('panels');Q=rows(P['P3_9'])
 E=expand(Q)[0]*F(17,100)
 assert E==F('.306374')
 r={j:1/(x*x)for x,j,v in Q};p={j:v for x,j,v in Q}
 # For the column carrying the target minimum, the source is at least its row minimum.
 def coeff(i,j,k=2):
  assert p[j][2]==min(p[j])
  a,b=p[i][k]-E,p[j][2]+E
  t=r[j]-r[i]
  return [(b*r[j]-a*r[i])/t,(a-b)/t,t>0]
 assert all(min(p[j])==p[j][2]for j in [5,4,9,2])
 L=coeff(5,4);U=coeff(2,9)
 assert not L[2]and U[2]
 minimum=(L[0]-U[0])/(L[1]-U[1])
 assert L[1]>U[1]
 other=[];caps=[]
 for k in [0,1]:
  V=coeff(2,4,k);assert V[2]and V[1]>L[1]
  cap=(V[0]-L[0])/(V[1]-L[1]);assert cap<minimum
  other.append(V);caps.append(cap)
 # Construct a single s, baseline and amplitude interval working for all favorable orders.
 s=F(3,4000);b=F(0)
 A={j:[(v-E)*(s+r[j])/s for v in y]for j,y in p.items()}
 B={j:[(v+E)*(s+r[j])/s for v in y]for j,y in p.items()}
 scale=min(map(min,B.values()))
 ratio=max(map(max,A.values()))/scale
 assert scale>0 and 1<ratio<F(107,100)
 for i,j in permutations(p,2):
  if {i,j}!={2,4}:assert max(A[i])<=min(B[j])
  else:
   for g in [(0,1,2),(1,0,2)]:
    assert all(A[i][l]<=B[j][g[l]]for l in range(3))
 # Original order amplitude choice, for transparent substitution.
 amp=[max(scale,max(v[q]for v in A.values()))for q in range(3)]
 assert all(abs(y[q]-amp[q]*s/(s+r[j]))<=E for j,y in p.items()for q in range(3))
 print(float(minimum),list(map(float,caps)),float(ratio),[float(t)for t in amp])
 dump('two_rows',dict(e=E,low=L,upper=U,other=other,required_s=minimum,maximum_s=caps,good_s=s,good_b=b,ratio=ratio,scale=scale,original_amplitude=amp))
if __name__=='__main__':main()
