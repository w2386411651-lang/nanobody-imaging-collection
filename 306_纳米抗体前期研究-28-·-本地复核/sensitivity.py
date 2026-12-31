"""One blank varied, then a separate grid precision stress test."""
from proof import *
from threshold import solve,EDGES,CONTROLS
import json
H=F('2.5');d=F('.17');r=F(1100)
def test(z,flat):
 k='T8'
 rows={s:list(points)for s,points in bounds(k,d).items()}
 diff=blank(k,'2C')-z
 rows['2C']=[(x,l+diff,u+diff,i)if x else (x,l,u,i)for x,l,u,i in rows['2C']]
 ids,pred=graph(k,r,EDGES)
 S={s:H if s=='2C'else O for s in V}
 low=[max(Z,rows[s][j][1])*S[s]for s,j in ids]
 left=ids.index(('2B',1));right=ids.index(('2C',9))
 if flat:
  pred=[u|pred[right]if u&(1<<left)else u for u in pred]
 else:
  low[right]=rows['2C'][-1][2]*H
 low[ids.index(('3C',9))]=max(F('.03'),low[ids.index(('3C',9))])
 fit={s:[]for s in V}
 for i,(s,j)in enumerate(ids):
  q=max(low[m]for m in range(len(ids))if pred[i]&(1<<m))
  zero=z if s=='2C'else blank(k,s)
  u,v=sorted(map(F,D['A_T8_'+s[0]+'_'+s[1]][j][2]))
  assert (j!=0 or q==0)and u-d*amplitude(k,s)<=zero+q/S[s]<=v+d*amplitude(k,s)
  fit[s].append(q)
 for pair in EDGES:
  i,j=pair.split(':')
  rho=r if pair in BASE else O
  assert 1/H<=S[i]/S[j]<=H
  x=grids(k)
  assert min(x[i][-1],x[j][-1]/rho)>=2*max(x[i][1],x[j][1]/rho)
  points=list(zip(x[i],fit[i]))+[(u/rho,v)for u,v in zip(x[j],fit[j])]
  assert all(a1>a2 or b1<=b2 for a1,b1 in points for a2,b2 in points)
 W=[(fit[j+'C'][-1]-fit[j+'B'][1])/max(S[j+s]*amplitude(k,j+s)for s in 'BC')for j in '123']
 assert W[1]==min(W)==(0 if flat else H*(c[-1][2]+b*d-z)/a)
 assert W[1]<F('.035') and (flat or min(W[0],W[2])>F('.035'))
 return dict(Q=str(W[1]),W=list(map(str,W)),scaled={s:list(map(str,v))for s,v in fit.items()})
def stress():
 k='T8'
 def once():
  out={}
  for s,d0 in [(H,d),(F('2.2996'),F('.188921'))]:
   out[str(s)]=[[q,bool(solve(d0,1/s,F(q),False)),bool(solve(d0,1/s,F(q),True))]for q in (399,400,401,450,500,501,1100,1999,2000,2001)]
  return out
 base=once()
 x=grids(k)
 changed={s:[v[1]*round(p/v[1])for p in v]for s,v in x.items()}
 dev=max(abs(m/p-1)for s in V for m,p in zip(changed[s][1:],x[s][1:]))
 assert dev<F(1,10**14)
 try:
  x.update(changed)
  alt=once()
 finally:
  grids.cache_clear()
 print('rounded',float(dev),alt)
 return dict(max_relative=str(dev),original=base,rounded=alt)
def main():
 assert __debug__ and CONTROLS==ctrl_ok('T8',d,H)
 cut=c[5][2]+b*d
 unchanged=json.loads(Path('audit.json').read_text())['peak']['W']
 assert len(unchanged)==9 and min(F(w)for k,w in unchanged.items()if not k.startswith('T8'))>F('.22')
 assert c[0][1]<blank('T8','2C')<cut<c[0][2] and c[5][-1]==62
 data=[]
 for zero in (c[0][1],blank('T8','2C'),cut):
  wt=test(zero,False)
  print('zero',float(zero),'Q upper percent',100*float(F(wt['Q'])))
  data.append(dict(zero=str(zero),peak=wt,flat=test(zero,True)))
 dump('sensitivity.json',dict(r=str(r),H=str(H),d=str(d),impossible_above=str(cut),blank=data,precision=stress()))
if __name__=='__main__':main()
