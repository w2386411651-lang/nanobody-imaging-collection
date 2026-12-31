"""Worst-case perturbation certificates. All original readings retained."""
from compute import *
E=F(1,2000);G=F(21,19)
def safe(p,r,mode):
 d0=[solve(a,b,r)[mode]for a,b in p]
 assert all(f==0 for d,f in d0)
 cost=max((d*c.span+E)/(c.span-2*E)for (d,f),ab in zip(d0,p)for c in ab)
 return cost,[witness(a,b,r,d,mode)|{'d0':str(d)} for (d,f),(a,b)in zip(d0,p)]
def lower(p):
 bounds=[]
 for j,(a,b)in enumerate(p):
  for i in range(1,len(a.x)):
   x=a.low[i]-a.high[0]-2*E;y=b.high[i]-b.low[0]+2*E
   # Minimize the linear-fractional necessary bound over the gain interval.
   v=min((x-h*y)/(2*(a.span+2*E+h*(b.span+2*E)))for h in (O/2,F(2)))
   bounds.append((v,j+1,a.row[0],a.row[i]))
 return max(bounds)
def criteria(p,mode='bounded'):
 assert all(x/y>G for a,b in p for x,y in zip(a.x[2:],a.x[1:-1]))
 U=min(b.x[-1]/(2*G*a.x[1])for a,b in p)
 for l,u,r in cells(p):
  if l<1 or l==u:continue
  L=l*G;H=min(u/G,U)if u else U
  if L>=H:continue
  r=(L+H)/2
  cost,ex=safe(p,r,mode)
  yield cost,L,H,r,ex
def main():
 assert __debug__
 data=load()[0];rows=[];docs={};yes=[];no=[]
 for k in ORDER[:6]:
  p=blocks(data,k)
  cost,L,H,r,ex=min(criteria(p),key=lambda v:v[:2])
  null,same=safe(p,O,'bounded')
  v,j,i,h=lower(p)
  relax,flag=max(solve(a,b,O)['affine']for a,b in p)
  rows.append(dict(group=k,right_suff_pct=percent(cost),r_lo_open=float(L),r_hi_open=float(H),r_example=float(r),null_suff_pct=percent(null),exclude_nonright_below_pct=percent(max(v,Z)),block=j,zero=i,positive=h,unbounded_null_unperturbed_pct=percent(relax)))
  docs[k]={'r':str(r),'lo':str(L),'hi':str(H),'cost':str(cost),'null':str(null),'below':str(v),'block':j,'zero':i,'positive':h,'right':ex,'same':same}
  if k in ORDER[:3]:yes.append(null)
  else:yes.append(cost);no.append(v)
  print(k,*[round(z,6)for z in list(rows[-1].values())[1:7]],j,i,h)
 print('common',float(max(yes)),float(min(no)))
 family=[];proof={};limits=[];required=[]
 for k in ORDER[:6]:
  p=blocks(data,k)
  right=k in ORDER[3:6];d=F(3,20)
  cost,L,H,r,ex=min(criteria(p,'offset'),key=lambda v:v[:2])
  if not right:
   cost,ex=safe(p,O,'offset');L=H=r=O
  required.append(cost)
  def bound(a,b,i):
   X=a.low[i]-a.high[0]-2*E;Y=b.high[i]-b.low[0]+2*E
   A=a.span+2*E;B=b.span+2*E
   assert Y+2*d*B>0
   return (X-2*d*A)/(Y+2*d*B)
  h,j,i=max((bound(a,b,i),j,i)for j,(a,b)in enumerate(p)for i in range(1,len(a.x)))
  a,b=p[j]
  U=(a.low[i]-a.high[0]-2*E-2*(b.high[i]-b.low[0]+2*E))/(2*(a.span+2*E+2*(b.span+2*E)))
  if right:
   assert b.high[i]-b.low[0]+2*E+(b.span+2*E)/4>0
   limits.append(U)
  raw=min(max(F(t)for t,w in z[0])for l,u,r0,z in json.loads(Path('exact.json').read_bytes())[k]['cells'] if right or r0=='1')
  family.append(dict(group=k,role='right'if right else 'null',example=float(r),sufficient_pct=percent(cost),H_at15=float(h)if right else '',excl_pct_at_H2=percent(U)if right else '',block=j+1 if right else '',zero=a.row[0]if right else '',positive=a.row[i]if right else '',raw_nominal_min_pct=percent(raw)))
  proof[k]=dict(r=str(r),lower=str(L),upper=str(H),safe=str(cost),blocks=ex,H=str(h),upperD=str(U),block=j+1,index=i)
  print(k,percent(cost),float(h),percent(U))
 print('offset',float(max(required)),float(min(limits)))
 assert max(required)<=F(1,8)and min(limits)>F(2136,10000)
 save('family.csv',family);dump('family.json',proof)
 save('direction.csv',rows);dump('direction.json',docs)
if __name__=='__main__':main()
