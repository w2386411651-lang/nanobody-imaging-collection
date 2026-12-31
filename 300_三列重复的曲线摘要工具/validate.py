"""Separate direct linear algebra check on positive source axes, and regression tests."""
from angle import *
from seeds import np,prepare
from restore import supplement,recover
from collections import Counter
def run():
 P=data();by=get('panels')|get('external');cert=get('certificates')
 qc=[];errors=[];nobs=0;units={};cross=0
 for key,R in P.items():
  assert len(R)>=3 and 0<R[0][0] and all(a[0]<b[0] for a,b in zip(R,R[1:]))
  x,m,G=prepare(R);n=len(x);Y=np.array(R,float)[:,1:]
  v=Y.reshape(-1);scale=((v-v.mean())**2).sum()
  T=np.trace(G);Z=phasors(R);ti=powers(R);i=ti.index(max(ti))
  gs={};de={}
  for b in [8,12,16]:
   q=encode(R,b);a=decode(q,True)
   for j,z in enumerate(Z):
    assert a[j].overlaps(z*Z[i].conjugate()/f(ti[i]).sqrt())
   co=np.array([complex(z)for z in decode(q,False)])
   gs[b]=(co[:,None]*co.conj()).real;de[b]=[]
  for hh in range(4,9):
   h=hh/4
   for K in x:
    g=1/(1+(K/x)**h);gc=g-g.mean()
    A=np.repeat(g,3);H=np.ones_like(A)
    X=np.hstack([H[:,None],A[:,None]*np.tile(np.eye(3),(n,1))]);W=np.vstack([H,A]).T
    def ols(D):
     coeff=np.linalg.lstsq(D,v,rcond=None)[0];resid=v-D@coeff
     return resid@resid
    rr=ols(X);shared=ols(W)
    base=scale-3*(gc@m)**2/(gc@gc)
    assert 0<=rr<=shared+scale*1e-12
    errors.extend([abs(shared-base)/scale,abs(rr-base+g@G@g/(g@g))/scale])
    for b in gs:
     delta=abs(g@(G-gs[b])@g)/(g@g)/T
     assert delta<=np.sin(np.pi/(1<<b))+1e-13
     de[b].append(delta)
    nobs+=1
  gnum=len(q['codes'])
  qc.append([key,by[key]['book'],n,gnum,12*gnum,*(format(max(de[b]),'.8g')for b in gs)])
  for b in ['common','raw',8,12,16]:
   w=cert[key+' '+str(b)];l,r=w['K'];yes=bool(l and r and F(r)/F(l)<=F(101,100))
   assert yes==bool(l and r and r/l<=1.01)
   assert yes==(key!='Kc3' and not(b==8 and key in ('U3','X7')))
   assert w['positive']==(key not in ['Kb3','Kc3'])
  units.setdefault(str(R),[]).append(key)
 assert max(errors)<1e-10
 dump('X8_input',P['X8']);q=encode(P['X8'],12);dump('X8_12',q)
 a=bound(q);assert a['K'][0]<24217.24378<a['K'][1] and a['positive']
 assert a['h']==[2,2]and a['K'][1]/a['K'][0]<1.01
 # exact all-zero and single nonzero rows
 for rows in [[[1,2,2,2],[2,3,3,3],[3,3,3,3]],[[1,2,2,2],[2,3,3,4],[3,3,3,3]],[[1,1,2,3],[2,4,6,8],[4,3,2,1]]]:
  R=[list(map(F,r))for r in rows]
  for b in [8,12,16]:
   q=encode(R,b);assert len(q['codes'])==max(0,sum(t>0 for t in powers(R))-1)
   assert len(decode(q,True))==len(R)
  assert recover(supplement(R))==samplegram(R)
 write('precision','key book n angles bits_12 max_sse_delta_per_T_8 max_sse_delta_per_T_12 max_sse_delta_per_T_16',qc)
 d=dict(data_blocks=len(P),distinct=len(units),duplicates=[q for q in units.values()if len(q)>1],grid=nobs,comparisons=len(errors),phase_checks=nobs*3,max_relative_to_total=float(format(max(errors),'.3g')),n=sum(v[2]for v in qc),codes=sum(v[3]for v in qc),bits=sum(v[4]for v in qc),max_share=[max(float(v[i])for v in qc)for i in [5,6,7]],summary_only=a)
 print(d);dump('validation',d)
if __name__=='__main__':run()
