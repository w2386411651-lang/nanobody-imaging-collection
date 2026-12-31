"""Audit from the source and saved witnesses, without graph or LP imports."""
from read_cftr import *
from itertools import combinations
assert __debug__
dct=load()[0]
E=json.loads(Path('evidence.json').read_text())
K=['D12','T2a','T27','T4','T8','G3a']
V=[j+c for c in 'BC'for j in '123']
ctrl=[a+':'+b for a,b in combinations(V,2)if a[1]==b[1]]
pairs=[j+'B:'+j+'C'for j in '123']
def raw(k,v):
 rows=dct[f'A_{k}_{v[0]}_{v[1]}']
 return [(F(x),min(map(F,y)),max(map(F,y)),i)for x,i,y in rows]
def bounds(k,v,d=0):
 rows=raw(k,v)
 span=max(u for x,l,u,i in rows)-min(l for x,l,u,i in rows)
 return span,[(x,l-span*d,u+span*d,i)for x,l,u,i in rows]
def order(seq):
 seq=sorted(seq)
 for (x,y),(p,q)in zip(seq,seq[1:]):
  assert y<=q and (x!=p or y==q)
def spancheck(l,u,r):
 assert min(l[-1][0],u[-1][0]/r)>=2*max(l[1][0],u[1][0]/r)
def ban(k,j,i,H,d):
 B,C=[bounds(k,j+s,d)[1]for s in 'BC']
 assert B[i][0]==C[i][0] and B[0][0]==C[0][0]==0
 rhs=C[i][2]-C[0][1]
 margin=B[i][1]-B[0][2]-max(H*rhs,rhs/H)
 assert margin>0
 return [k,j,B[0][-1],B[i][-1],str(margin)]
def verify(name,e):
 H,d=map(F,[e['H'],e['d']]);g=e['groups']
 assert set(g)==set(K)
 assert [len(g[k]['controls'])for k in K]==[6,4 if H==2 else 5,5,4,5,5]
 assert [ban(k,j,row-lo,H,d)for k,j,lo,row,m in e['exclude']]==e['exclude']
 assert [x[0]for x in e['exclude']]==(K[3:5]if name.startswith('corner')else K[3:])
 count=0;W={}
 for k,p in g.items():
  r=F(p['r']);s={v:F(p['scales'][v])for v in V}
  assert (r==1 if k in K[:3] else r>1)and min(s.values())>0
  if name.startswith('corner')and k!='T8':assert p==E['cases']['corner0_peak']['groups'][k]
  if not name.startswith('basic')and k=='T8':
   assert r==1100 and all(s[v]==(H if v=='2C'else 1) for v in V)
  if H!=2:assert p['controls']==E['cases']['peak']['groups'][k]['controls']
  pts={};D={}
  for v in V:
   D[v],rows=bounds(k,v,d)
   q=raw(k,v)[0];zero=(q[1]+q[2])/2
   assert len(rows)==len(p['ys'][v])and F(p['ys'][v][0])==q[0]==0
   pts[v]=[]
   for (x,l,u,i),y in zip(rows,p['ys'][v]):
    y=F(y)
    assert l<=zero+y<=u and y>=0
    pts[v].append((x,y*s[v]));count+=1
   order(pts[v])
  assert len(set(p['controls']))==len(p['controls']) and set(p['controls'])<=set(ctrl)
  for tag in p['controls']+pairs:
   i,j=tag.split(':');ratio=r if tag in pairs else F(1)
   assert 1/H<=s[j]/s[i]<=H
   spancheck(pts[i],pts[j],ratio)
   order(pts[i]+[(x/ratio,z)for x,z in pts[j]])
   if ratio>1:
    assert [x for x,z in pts[i]]==[x for x,z in pts[j]]
    W[k+i[0]]=(pts[j][-1][1]-pts[i][1][1])/max(D[i]*s[i],D[j]*s[j])
 assert count==348 and len(W)==9 and min(W.values())>=0
 if not name.startswith('basic'):
  assert all(w>F('.021')for key,w in W.items()if key!='T82')
  assert W['T82']==(0 if 'flat'in name else H*(t+b*d)/a)
  if 'peak'in name:assert F(g['T8']['ys']['2B'][1])==0
 return dict(positions=count,Q=str(min(W.values())),W={k:str(w)for k,w in W.items()})
def checkfree(H,d,r,p):
 j=str(p['block']);B,C=[bounds('G3a',j+s,d)[1]for s in 'BC']
 spancheck(B,C,r)
 beta,alpha=map(F,[p['beta'],p['alpha']])
 assert 1/H<=beta<=H
 seq=B+[(x/r,alpha+beta*l,alpha+beta*u,i)for x,l,u,i in C]
 assert all(l<=v for x,l,u,i in seq for y,w,v,j in seq if x<=y)
A,g=bounds('G3a','1B');B,h=bounds('G3a','1C')
a,y=bounds('T8','2B');b,z=bounds('T8','2C')
X=g[-1][1]-g[0][2];Y=h[-1][2]-h[0][1]
t=z[-1][2]-sum(z[0][1:3])/2
assert E['constants']==dict(zip('ABXYabt',map(str,[A,B,X,Y,a,b,t])))
def G(H):return (X-Y*H)/(2*(A+B*H))
cap=F(20,7)
assert (sum(z[0][1:3])/2-z[5][2])/b==F(E['d_needed'])>G(cap)>0
cn=E['counterexample']
assert cn['r']=='3/4' and len(cn['extremes'])==len(cn['other_blocks'])==2
for H,p in zip([F(1),cap],cn['extremes']):
 assert F(p['beta'])==H and p['block']==1
 checkfree(H,G(H),F(3,4),p)
for (l,u),p in zip([(F(1),F(2)),(F(2),cap)],cn['other_blocks']):
 assert F(p['d'])<=G(u) and [m['block'] for m in p['examples']]==[2,3]
 for m in p['examples']:checkfree(l,F(p['d']),F(3,4),m)
def deriv(H):
 return t+b*G(H)-H*b*(Y*A+B*X)/(2*(A+B*H)**2)
L,U=map(F,E['Hstar']);m,n=map(F,E['sup'])
assert F('2.299')<L<U<F('2.300') and F('.1888')<G(U)<G(L)<F('.189')
assert deriv(L)>0>deriv(U) and 0<m==L*(t+b*G(U))/a<n==U*(t+b*G(L))/a
assert n-m<F(1,10**28)
assert [ban(k,j,row-lo,F('2.3'),F('.189'))for k,j,lo,row,v in E['rectangle_exclusions']]==E['rectangle_exclusions']
assert len(E['cases'])==14
for mode in ('flat','peak'):
 C=[E['cases']['corner%d_%s'%(i,mode)]for i in range(4)]
 assert {(F(c['H']),F(c['d']))for c in C}=={(F(h),F(d))for h in ('2.299','2.3') for d in ('.1888','.189')}
VFY={name:verify(name,c)for name,c in E['cases'].items()}
assert E['cases']['flat']['H']==E['cases']['peak']['H']=='5/2'
assert E['cases']['flat']['d']==E['cases']['peak']['d']=='17/100'
print('witness cases, source positions',len(VFY),sum(e['positions']for e in VFY.values()))
dump('audit.json',VFY)
