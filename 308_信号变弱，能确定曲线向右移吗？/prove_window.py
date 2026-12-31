"""Independent finite certificate for the entire worst-case window.
No optimization, gridding, or approximate inequalities. See theorem.md.
"""
from read_cftr import F,load,dump
from collections import namedtuple
data,_=load()
spec={'D12':(1,[.75,1,1.25]),'T2a':(1,[1,1,1.5]),'T27':(1,[1.25,1,1]),
      'T4':(3000,[.75,2,1]),'T8':(450,[.75,1,1]),'G3a':(7,[1,.75,1])}
E=F(6,10000);O=F(1)
Curve=namedtuple('Curve','x l u D zero')
def get(k,m,side):
 rows=data[f'A_{k}_{m}_{side}']
 assert all(i==rows[0][1]+j for j,(_,i,_)in enumerate(rows))
 x,l,u=zip(*[(F(a),*sorted(map(F,t)))for a,i,t in rows])
 assert x[0]==0 and all(95*s>105*t for s,t in zip(x[1:],x))
 return Curve(x,l,u,max(u)-min(l),(l[0]+u[0])/2)
def span(k,m,side):return get(k,m,side).D
def pair(k,m):
 a,b=(get(k,m,s)for s in 'BC')
 assert a.x==b.x
 return a,b
t=get('T8',2,'C');A=t.zero-t.u[5];B=t.D
g,h=pair('G3a',1)
N=g.l[-1]-g.u[0]-2*(h.u[-1]-h.l[0]);M=2*(g.D+2*h.D)
def low(e):return (A+2*e)/(B-2*e)
def high(e):return (N-6*e)/(M+12*e)
def fit(a,b,r,beta,d,pin=False,expand=F(0)):
 # Nominal data or duplicate intervals enlarged at both ends for counterexample.
 assert F(1,2)<=beta<=2
 lo=[];hi=[];Y=[]
 for c,f,s in [(a,O,O),(b,r,beta)]:
  w=expand+d*(c.D+2*expand)
  Y.append([(x/f,s*(l-w),s*(u+w))if (not pin or x)else (F(0),s*c.zero,s*c.zero)
            for x,l,u in zip(c.x,c.l,c.u)])
 for x,v,w in Y[0]:
  for y,t,q in Y[1]:
   if x<=y:lo.append(v-q)
   if x>=y:hi.append(w-t)
 alpha=a.zero-beta*b.zero if pin else (max(lo)+min(hi))/2
 assert max(lo)<=alpha<=min(hi)
 allpts=Y[0]+[(x,l+alpha,u+alpha)for x,l,u in Y[1]]
 out=[]
 for x,l,u in sorted(allpts):
  v=max(v for z,v,w in allpts if z<=x)
  assert l<=v<=u
  if pin:assert v>=a.zero
  out.append([str(x),str(v)])
 return dict(r=str(r),beta=str(beta),alpha=str(alpha),d=str(d),nodes=out)
def positive():
 out={}
 for k,(r,scales)in spec.items():
  r=F(r)
  for j,h in enumerate(scales,1):
   a,b=pair(k,j)
   assert a.D>=B and b.D>=B and B>2*E
   for x in a.x:
    for y in b.x:
     if x*r==y:assert x==y
     elif x*r<y:assert 105*x*r<95*y
     else:assert 95*x*r>105*y
   assert 95*b.x[-1]>=2*105*a.x[1]*r
   out[k+str(j)]=[fit(a,b,r,O,low(0)),fit(a,b,r,F(h),low(0),True)]
 return out
def endpoints():
 result={}
 for e in (F(0),E):
  # T8. Move both blanks up, row 59 maximum down, row 61 minimum up,
  # row 62 maximum down. Endpoint inequalities are linear in e.
  l=list(t.l);u=list(t.u);l[0]+=e;u[0]+=e;u[2]-=e;l[4]+=e;u[5]-=e
  assert all(a<=b for a,b in zip(l,u))
  assert max(u)==u[2] and min(l)==l[4]
  assert (l[0]+u[0])/2-u[5]==A+2*e and max(u)-min(l)==B-2*e
  # At d=high(e), excluding r<=1 by a zero and a positive dose.
  for k,j,i in [('G3a',1,9),('T4',2,6),('T8',2,9)]:
   a,b=pair(k,j)
   for s in (F(1,2),F(2)):
    # Want (X-(2+2s)e) - 2 d (DA+s DC+2(1+s)e) >= 0.
    # Multiplication by M+12e removes denominator and cancels e^2.
    X=a.l[i]-a.u[0]-s*(b.u[i]-b.l[0])
    gap=X-2*(1+s)*e-2*high(e)*(a.D+s*b.D+2*(1+s)*e)
    assert gap>=0 and (gap==0)==(k=='G3a'and s==2)
  # At the upper endpoint the counterexample widens all duplicate
  # pairs outwards in the first block only. Others remain unchanged.
  result[str(e)]=[fit(*pair('G3a',j),F(3,4),s,high(e),False,e if j==1 else F(0))
                  for j,s in enumerate((F(2),O,O),1)]
 return result
def main():
 assert __debug__
 out=dict(nominal=positive(),counterexamples=endpoints())
 L=F(0);U=E
 assert low(L)<high(L)and low(U)>high(U)and min(A,B,N,M)>0
 for _ in range(90):
  m=(L+U)/2
  if low(m)<high(m):L=m
  else:U=m
 out['constants']=dict(zip('ABNM',map(str,[A,B,N,M])))
 out['critical_e']=[str(L),str(U)]
 print('critical',float(L),float(U),float(low(L)))
 print('A B N M',*[float(v)for v in (A,B,N,M)])
 for e in [F(0),F(1,2000),F(55,100000),F(56,100000),E]:
  print(float(e),float(low(e)),float(high(e)),float(high(e)-low(e)))
 dump('window.json',out)
if __name__=='__main__':main()
