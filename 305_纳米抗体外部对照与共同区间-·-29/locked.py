"""Three series against a single reference, same control ordering and fixed scales.
Sharp simultaneous range with all coordinates except three terminal fits locked."""
from exact import *
from extract import Path,dump,json,csv
def solve(src,H,d):
 ks=['U4','U1','U2','U3']
 X=[Curve(readseries(src[k],'raw',0),True)for k in ks]
 # With r_j>1 (the only possible direction), the start is reference node 1
 # and the end always coincides with that control's terminal observation.
 L=[c.D*(c.l[-1]-d)for c in X[1:]]
 U=[c.D*(c.u[-1]+d)for c in X[1:]]
 assert min(L)>0
 R=max(a/b for a,b in zip(L,U));P=H*min(U);K=P*R;D=X[0].D
 assert P==H*U[1]and R==L[0]/U[0]
 S=[O,P/U[0],H,F(2)];r=F(125)
 assert max(S)/min(S)<=H and all(s*c.D<=D for s,c in zip(S,X))
 locked=[Z,K,K,F(28),F(55),F(90)]
 E=[]
 for v in (K,P):
  z=[locked]+[[Z,Z,Z,Z,K,v] for _ in range(3)]
  y=[]
  for i,c in enumerate(X):
   t=[a/S[i]+c.base for a in z[i]]
   assert len(t)==len(c.x)==6 and t[0]==c.base
   assert all(l-d*c.D<=b<=u+d*c.D for b,(_,l,u,_)in zip(t,c.raw))
   y.append(t)
  for i,j in combinations(range(4),2):
   q=r if i==0 else O
   pts=[(x,(b-X[i].base)*S[i])for x,b in zip(X[i].x,y[i])]+[(x/q,(b-X[j].base)*S[j])for x,b in zip(X[j].x,y[j])]
   assert all(x>t or a<=b for x,a in pts for t,b in pts)
   assert min(X[i].last,X[j].last/q)>=2*max(X[i].first,X[j].first/q)
   if i==0:assert X[j].last/(q*X[i].first)==80
  E.append(dict(W=str((v-K)/D),fit=[list(map(str,t))for t in y],scaled=[list(map(str,t))for t in z]))
 assert [(i,j)for i in range(4)for j in range(6) if E[0]['fit'][i][j]!=E[1]['fit'][i][j]]==[(1,5),(2,5),(3,5)]
 return dict(names=ks,H=str(H),d=str(d),r=str(r),overlap=80,scales=list(map(str,S)),K=str(K),P=str(P),D=str(D),L=list(map(str,L)),U=list(map(str,U)),examples=E)
def main():
 assert __debug__
 src=json.loads(Path('panels.json').read_bytes())['series']
 data=[solve(src,H,d)for H,d in SET]
 with open('locked.csv','w',newline='',encoding='utf-8-sig')as f:
  w=csv.writer(f);w.writerow('H d id row x allowed_low allowed_high scale flat_fit rise_fit flat_scaled rise_scaled changed'.split())
  for u in data:
   f,g=u['examples']
   print(u['H'],float(F(g['W'])))
   for i,n in enumerate(u['names']):
    raw=readseries(src[n],'raw',0);q=Curve(raw,True);d=F(u['d'])
    for j,(x,l,h,b)in enumerate(raw):
     lower,upper=(l-d*q.D,h+d*q.D)if x else(b,b)
     vals=[F(v[k][i][j])for k in ('fit','scaled')for v in (f,g)]
     w.writerow([float(F(u['H'])),float(d),n,4+j,int(x),*map(float,[lower,upper,F(u['scales'][i]),*vals]),int(vals[0]!=vals[1])])
 dump('locked.json',data)
if __name__=='__main__':main()
