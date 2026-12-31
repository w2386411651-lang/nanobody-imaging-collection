"""Content and two functional readouts. Feasibility via elimination of the shared scale."""
from readouts import *
def inter(arr):
 arr=list(arr)
 return max(b[0]for b in arr),min(b[1] for b in arr)
def bands(t=1,extra=False,dpp=F(0)):
 out={}
 for r in data('content'):
  v={'C':box(r['C']),'time':int(r['month'])}
  for k in 'RH':
   w=F(r['d'+k]) + (half(r['d'+k])if extra else 0)
   a,b=box(r[k]);v[k]=(a-t*w,b+t*w)
  for k in ('SEC','I','P'):
   a,b=box(r[k],100);v[k]=(a-dpp/100,min(1,b+dpp/100))
  v['F']=(max(0,sum(v[k][0]for k in ('SEC','I','P'))-2),min(v[k][1]for k in ('SEC','I','P')))
  v['M']=(v['F'][0],F(1))
  v['totalRP']=sum(F(r[k]) for k in 'P p1 p2 p3 p4 p5 p6 p7'.split())
  out[r['id']]=v
 return out
def calc(d,kind='M',useC=True,groups='fixed',s=1):
 rows={}
 for i,r in d.items():
  c=r['C']if useC else (F(1),F(1));a=r[kind]if kind!='one'else (F(1),F(1))
  q=c[0]*a[0],c[1]*a[1]
  R,H=[(r[k][0]/s,r[k][1]*s)for k in 'RH']
  g={'fixed':0,'post':int(bool(r['time'])),'time':r['time']}[groups]
  rows[i]=(q,R,H,g)
 A={};B={}
 for g in sorted(set(u[3] for u in rows.values())):
  A[g]=inter(div(R,q)for q,R,H,j in rows.values()if j==g)
  B[g]=inter(div(H,q)for q,R,H,j in rows.values()if j==g)
 W=inter(div(R,H)for q,R,H,j in rows.values())
 V=inter([W]+[div(A[g],B[g])for g in A])
 ar=all(a<=b for a,b in A.values()); bh=all(a<=b for a,b in B.values())
 out=dict(compatible=ar and bh and V[0]<=V[1],R=ar,H=bh,A=A,B=B,W=W,V=V)
 if out['compatible']:
  def limits(g,v):
   return inter([B[g],(A[g][0]/v,A[g][1]/v)])
  def mid(p):
   assert p[0]<=p[1]
   return (p[0]+p[1])/2
  v=mid(V); x={g:mid(limits(g,v))for g in A}
  base=min(x)
  witness={}
  for i,(q,R,H,g)in rows.items():
   qi=mid(inter([q,(R[0]/(v*x[g]),R[1]/(v*x[g])),(H[0]/x[g],H[1]/x[g])]))
   witness[i]={'Q':qi,'R':v*x[g]*qi,'H':x[g]*qi}
   assert R[0]<=witness[i]['R']<=R[1] and H[0]<=witness[i]['H']<=H[1]
  knots=list(V)+[a/b for g in A for a,b in zip(A[g],B[g])if V[0]<=a/b<=V[1]]
  gains={}
  for g in A:
   if g==base:continue
   ran=[div(limits(g,u),limits(base,u))for u in knots]
   gains[g]=(min(z[0]for z in ran),max(z[1]for z in ran))
  out.update(v=v,x=x,gains=gains,witness=witness)
 return out
def cutoff(fun,lo,hi):
 if fun(lo):return lo
 assert fun(hi)
 for _ in range(32):
  mid=(lo+hi)/2
  if fun(mid):hi=mid
  else:lo=mid
 return hi
def full():
 d=bands();out={'bands':d,'cases':{},'checks':{}}
 for useC in [True,False]:
  for kind in ('one','SEC','F','M'):
   key=('C_' if useC else 'unit_')+kind
   def run(sub=d,g='fixed',s=1):return calc(sub,kind,useC,g,s)
   test=run();out['cases'][key]=a={'fixed':test,'post':run(g='post'),'time':run(g='time'),
   'no0':run({i:r for i,r in d.items()if i!='0'}),'noRPissues':run({i:r for i,r in d.items()if abs(r['totalRP']-100)<=F('0.05')}),
   'loo':{j:run({i:r for i,r in d.items()if i!=j})['compatible']for j in d},
   'extra_round':run(bands(1,True))['compatible'],'t':{t:run(bands(t))['compatible']for t in [0,1,2]},
   's_min':cutoff(lambda s:run(s=s)['compatible'],F(1),F(2)),
   't_min':cutoff(lambda t:run(bands(t))['compatible'],F(0),F(4))}
   if kind in ('F','M'):
    a['pp_min']=cutoff(lambda u:run(bands(1,False,u))['compatible'],F(0),F(6))
 for i,r in d.items():
  if i=='0':continue
  z=d['0']
  obs=div(r['R'],z['R'])[1]
  c=div(r['C'],z['C'])[0]
  out['checks'][i]=dict(maxR=obs,minC=c,minCS=c*div(r['SEC'],z['SEC'])[0],minCF=c*div(r['F'],z['F'])[0],minCM=c*r['M'][0],minM=r['M'][0],ratio=obs/(c*r['M'][0]))
 for t in [0,1,2]:
  u=bands(t)
  out['free'+str(t)]=study({i:(r['R'],r['H'])for i,r in u.items()})
 return out
if __name__=='__main__':save('balance',full())
