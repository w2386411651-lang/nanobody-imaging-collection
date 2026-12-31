"""Extremal witnesses on the common positive interval. Decimals only for log evaluations."""
from hill import *
from decimal import Decimal as R,localcontext
def dec(q):return q if type(q)==R else R(q.numerator)/R(q.denominator)
def check(Q,Y,f=O):
 for (x,l,u),v in zip(Q,Y,strict=True):assert f*l<=v<=f*u,(x,l,u,v,f)
def hillrise(A,B,D,H,h):
 N=10000**h;b=2**h;m=100**h
 L=A[-1][1];y=B[-1][1]/H;u=A[2][2]
 assert u>L*m/N and y>L*b/N
 T0=(L-u)/(u/m-L/N)
 Tc=b*(L-y)/(y-L*b/N)
 assert T0>0
 T=max(T0,Tc)
 a=L*(1+T/N);t=N*(a/y-1)
 assert t>T and b*t<=N*T
 check(A,[a*x**h/(x**h+T)for x,l,v in A])
 check(B,[H*a*x**h/(x**h+t)for x,l,v in B])
 W=(y-a/(1+T))/D
 assert W>0
 if T0<Tc:
  assert (b+1-N)*T0*T0+2*b*T0+N*b<0 and (b+1-N)*T0+b<0
  assert W==y*(1-F(1,b))*T/(1+T)/D and b*t==N*T
 else:assert W==(y-u*(1+T0/m)/(1+T0))/D
 return dict(T0=str(T0),Tc=str(Tc),a=str(a),T=str(T),tB=str(t),ratio_h=str(t/T),W=str(W))
def concave(A,B,D,H):
 y=dec(B[-1][1]/H);L=dec(A[-1][1])
 p,j=max(((dec(l)/y).ln()/(dec(x)/2).ln(),x) for x,l,u in A if l>0)
 def bound(x,v):
  low=dec(next(l for xx,l,u in A if xx==x))
  return v*(1-(v/low)**(R(2).ln()/(dec(x)/2).ln()))
 z=bound(j,y)
 assert j in (1000,10000)and 0<y<5<dec(A[-2][1])<L/2
 assert min(bound(j,R(5)),bound(10000,R(5)),bound(10000,L/2),L/2-dec(A[0][2]))>z+R('.01')
 for Q,f,k in [(A,O,2),(B,H,10000)]:
  for x,l,u in Q:
   v=dec(f)*y*(dec(x)/k)**p
   if (Q is A and x==j)or(Q is B and x==10000):assert abs(v-dec(l))<R('1e-43')
   else:assert dec(l)+R('.01')<v<dec(u)-R('.01')
 assert abs(y*(1-2**(-p))-z)<R('1e-43')
 return dict(p=float(p),j=int(j),W=float(z/dec(D)))
def slopes(A,BS,D,H):
 L=A[-1][1];U=A[1][2];M=(L-U)/3
 a=[F(14),U,U+M,U+2*M,L]
 check(A,a)
 assert 3**100>10**47 and 3**2<10
 for e in [0,1]:
  b=list(map(F,[1,2,3,8,14+e]))
  for B in BS:check(B,b,2)
  v=b[:4]+a[:1]+b[4:]+a[1:2]
  assert all(0<=t-s<M*F('.47')for s,t in zip(v,v[1:]))
  assert v.count(14)==2-e
  assert all(t-s>0 for s,t in zip(v,v[1:]))or e==0
 J=H*BS[1][2][2];q=R('1.25').log10()
 w=(dec(L)-dec(J))/(2+2*q);k=dec(J)+w*q
 # B(100) at .8 and A(10000) respectively fix the two outer contacts.
 for i,B in enumerate(BS):
  f=F('1.7')if i==0 else H
  assert 1/H<=f<=H
  for j,((x,l,u),v) in enumerate(zip(B,[R(1),R(2),dec(J),k,k])):
   if i==1 and j==2:assert f*u==J
   else:assert dec(l*f)<v<dec(u*f),(i,j,v)
 assert R(2)<dec(J) and dec(J)-2<w
 for (x,l,u),v in zip(A[:-1],[k,k,k+q*w,k+(1+q)*w]):
  assert dec(l)<v<dec(u)
 assert abs(k+(2+q)*w-dec(L))<R('1e-43')
 assert w>dec(M)
 return dict(M=str(M),norm=str(M/D),A=list(map(str,a)),J=str(J),K=float(k),M125=float(w),norm125=float(w/dec(D)))
def main():
 s=get('cohort')['series'];results={}
 for H,d in SET:
  A,D,_=data(s['U4'],d);L=A[-1][1]
  BS=[data(s['U'+i],d)for i in '123']
  with localcontext()as ctx:
   ctx.prec=60
   z=slopes(A,[v[0]for v in BS],D,H)
  print('slope',float(F(z['norm'])),z['norm125'])
  rows=[]
  for i,(B,E,_)in enumerate(BS,1):
   Q=H*B[-1][2]
   assert Q<40<L and Q>0 and max(D,H*E)==D
   check(A,[0,0,40,55,L]);check(B,[0,0,0,0,Q],H)
   assert [x for x,l,u in A]==[x for x,l,u in B]==[1,10,100,1000,10000]
   bound=Q/L
   dcrit=(L+d*D-2*H*(B[-1][2]-d*E))/(D+2*H*E)
   assert (bound>=F(1,2))==(d>=dcrit)
   with localcontext()as ctx:
    ctx.prec=54
    c=concave(A,B,D,H)
    ctx.prec=86
    assert c==concave(A,B,D,H)
   r=[hillrise(A,B,D,H,h)for h in [1,2]]
   print(H,i,c,[round(float(F(t['W'])),7)for t in r])
   assert all(0<c['W']<float(F(t['W']))for t in r)
   rows.append(dict(i=i,D=str(D),E=str(E),L=str(L),U=str(B[-1][2]),cap=str(bound),dcrit=str(dcrit),concave=c,hill=r))
  results[str(H)]=dict(slopes=z,rows=rows)
 dump('shape.json',results)
if __name__=='__main__':main()
