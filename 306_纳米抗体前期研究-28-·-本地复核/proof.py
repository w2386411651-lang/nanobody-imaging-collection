"""Upper bound and attained range of the weakest vertical overlap."""
from witness import *
from pathlib import Path
import csv
A,B=[amplitude('G3a','1'+s)for s in 'BC']
a,b=[amplitude('T8','2'+s)for s in 'BC']
g1,g2=[nodes('G3a','1'+s,Z,False)for s in 'BC']
X=g1[-1][1]-g1[0][2]
Y=g2[-1][2]-g2[0][1]
c=nodes('T8','2C',Z,False)
t=c[-1][2]-blank('T8','2C')
need=(blank('T8','2C')-c[5][2])/b
def G(H):return (X-Y*H)/(2*(A+B*H))
def ub(H,d):return H*(t+b*d)/a
def slope(H):return t+b*(A*X-2*A*Y*H-B*Y*H**2)/(2*(A+B*H)**2)
Hcap=F(20,7)
Hs=[F('2.299'),F('2.300')]
ds=[F('.1888'),F('.189')]
def nonright(H,d,k,j,i):
 l,u=[nodes(k,j+s,d,False)for s in 'BC']
 assert l[i][0]==u[i][0]
 gap=l[i][1]-l[0][2];y=u[i][2]-u[0][1]
 delta=gap-max(y/H,y*H)
 assert delta>0
 return [k,j,l[0][-1],l[i][-1],str(delta)]
req=[('T4','2',6),('T8','2',9),('G3a','1',9)]
def fixed(H):
 d=G(H);r=F(3,4)
 p,q=[nodes('G3a','1'+s,d,False)for s in 'BC']
 assert independent(p)==independent(q)==None
 assert min(p[-1][0],q[-1][0]/r)>=2*max(p[1][0],q[1][0]/r)
 low=max(l-H*w for x,l,u,i in p for y,v,w,j in q if r*x<=y)
 high=min(u-H*v for x,l,u,i in p for y,v,w,j in q if y<=r*x)
 assert low<=high
 return dict(H=str(H),d=str(d),beta=str(H),alpha=str((low+high)/2),block=1)
def necessary():
 assert min(X,Y,A,B,a,b)>0 and need>G(Hcap)>0 and c[5][-1]==62
 counter=[fixed(H)for H in (O,Hcap)]
 fallback=[]
 for l,u,d in [(O,F(2),F('.214')),(F(2),Hcap,F('.145'))]:
  assert d<=G(u)
  fallback.append(dict(lo=str(l),hi=str(u),d=str(d),examples=[fit('G3a',j,F(3,4),d,1/l)for j in (2,3)]))
 L,U=O,Hcap
 assert slope(L)>0>slope(U)
 for _ in range(95):
  M=(L+U)/2
  if slope(M)>0:L=M
  else:U=M
 assert Hs[0]<L<U<Hs[1]and ds[0]<G(U)<G(L)<ds[1]
 lower=ub(L,G(U));upper=ub(U,G(L))
 assert F('.0206092749959145')<lower<upper<F('.0206092749959146')and upper-lower<F(1,10**28)
 assert a>b*Hcap and ub(Hs[1],ds[1])<F('.021')
 print('H*,d*,sup',float(L),float(G(L)),float(lower),'T8 minimum widening',float(need))
 print('example',float(ub(F('2.5'),F('.17'))))
 return dict(constants=dict(zip('ABXYabt',map(str,[A,B,X,Y,a,b,t]))),d_needed=str(need),counterexample=dict(r='3/4',extremes=counter,other_blocks=fallback),
  rectangle=[list(map(str,m))for m in (Hs,ds)],Hstar=[str(L),str(U)],dstar=[str(G(U)),str(G(L))],sup=[str(lower),str(upper)],
  rectangle_exclusions=[nonright(Hs[1],ds[1],*e)for e in req[:2]])
def fitcase(H,d,kind):
 isbox=kind.startswith('corner')
 dual=kind!='reference'
 groups={}
 for k in K:
  ctrl=ctrl_ok(k,d,H)
  if dual and k=='T8':
   r=F(1100)
   p=T8(d,H,'flat'in kind,r)
  else:
   r=TARGET[k]
   h0,d0=(Hs[0],ds[0])if isbox else (H,d)
   p=s_solve(k,d0,1/h0,r,BASE+ctrl,True)
  assert p
  groups[k]=dict(r=str(r),controls=ctrl,**p)
 exc=[nonright(H,d,*e)for e in (req[:2] if isbox else req)]
 return dict(H=str(H),d=str(d),role=kind,groups=groups,exclude=exc)
def make():
 assert __debug__
 cert=necessary()
 cases={}
 for h,d in SET:
  ref=fitcase(1/h,d,'reference')
  for k in K:
   for tag in CTRL:
    if tag not in ref['groups'][k]['controls']:contradiction(k,tag,d,h)
  cases['basic_'+str(h.numerator) + '_' +str(h.denominator)]=ref
 for k in ['flat','peak']:
  cases[k]=fitcase(F('2.5'),F('.17'),k)
  cases['near_'+k]=fitcase(F('2.2996'),F('.188921'),k)
  for i,(H,d) in enumerate(product(Hs,ds)):
   cases[f'corner{i}_'+k]=fitcase(H,d,'corner_'+k)
 cert.update(cases=cases)
 dump('evidence.json',cert)
 export(cases)
def export(cases):
 with open('witness.csv','w',newline='',encoding='utf-8')as f,open('overlap.csv','w',newline='',encoding='utf-8')as u:
  wr=csv.writer(f);ww=csv.writer(u)
  wr.writerow('case H d name node block_condition excel_row x_M raw_1 raw_2 allowed_low allowed_high fitted_original fitted_minus_blank scale scaled_response'.split())
  ww.writerow('case H d name block r positive_overlap_factor left_scaled right_scaled scale_span W_percent'.split())
  for name,case in cases.items():
   if name.startswith('corner'):continue
   H,d=map(F,[case['H'],case['d']])
   for k,p in case['groups'].items():
    z={};s={};r=F(p['r'])
    for v in V:
     s[v]=F(p['scales'][v]);z[v]=[]
     src=D['A_'+k+'_'+v[0]+'_'+v[1]]
     for j,((x,l,h,i),value)in enumerate(zip(nodes(k,v,d,True),p['ys'][v])):
      y=F(value);zero=blank(k,v);z[v].append(y*s[v])
      wr.writerow([name,float(H),float(d),k,j,v,i,*map(float,[x,*map(F,src[j][2]),l+zero,h+zero,y+zero,y,s[v],z[v][-1]])])
    if r==1:continue
    for j in '123':
     l,u=j+'B',j+'C';span=max(amplitude(k,v)*s[v]for v in (l,u))
     L=z[l][1];R=z[u][-1]
     ww.writerow([name,float(H),float(d),k,j,int(r),*map(float,[grids(k)[u][-1]/(r*grids(k)[l][1]),L,R,span,100*(R-L)/span])])
if __name__=='__main__':make()
