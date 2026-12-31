"""Check the coalescing 11-node construction by integer arithmetic, then high-precision sign checks."""
from decimal import Decimal as D,getcontext
getcontext().prec=64
A=[-12,324,-324,12];B=[-132,972,972,-132];C=[-412,2916,-2916,412]
def check():
 for n in range(12):
  s=sum(C[j]*j**n+(n*B[j]*j**(n-1) if n else 0)+(n*(n-1)*A[j]*j**(n-2) if n>1 else 0)for j in range(4))
  assert s==(5184 if n==11 else 0)
 u=[0]*5
 for i,U in enumerate([C,B,A]):
  for j,V in enumerate([C,B,A]):u[i+j]+=U[0]*V[3]-U[1]*V[2]
 assert u==[8333312,0,952320,0,104832]
 q=(D(u[0])/u[4]).sqrt();s=(2*q-D(u[2])/u[4]).sqrt()
 W=[v+s*w for v,w in zip(B,A)];V=[q*a-c for a,c in zip(A,C)]
 det=W[0]*W[3]-W[1]*W[2]
 assert -10351<det<-10350
 def mul(a,b):
  return [a[i]*b[j]+a[2+i]*b[j+1]for j in (0,2)for i in (0,1)]
 R=[a/det for a in mul([W[3],-W[1],-W[2],W[0]],V)]
 L=[a+b for a,b in zip(mul(A,R),B)]
 assert max(abs(x+y)for x,y in zip(mul(L,R),C))<D('1e-53')
 for a in map(D,['.060','.062']):
  vals=[-a*L[0]-L[2],-a*L[1]-L[3],a*R[1]-R[0],a*R[3]-R[2]]
  assert min(vals)>D('.1595')
  print('pure-state coefficients',list(map(float,vals)))
 print('11-node limiting derivatives, determinant and factor signs verified')
if __name__=='__main__':check()
