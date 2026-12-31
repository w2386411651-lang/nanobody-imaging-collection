"""Common denominator checks. Closed ranges; no joint-sampling inference."""
import csv,json,math
from pathlib import Path
def rows(stem):
 with open(stem+'.csv',encoding='utf8')as src:return list(csv.DictReader(src))
def save(stem,x):
 Path(stem+'.json').write_bytes((json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode())
def ratio(x,y):return x[0]/y[1],x[1]/y[0]
def common(xy):
 z=[ratio(y,x)for x,y in xy]
 l=max(q[0]for q in z);u=min(q[1]for q in z)
 return dict(lower=l,upper=u,scale=max(1,(l/u)**.25),only_output=max(1,(l/u)**.5),
             fixed_one=max(1,math.sqrt(l),1/math.sqrt(u)),at5=l/u<=1.05**4)
def monotone(xy,f):
 z=[(x[0]/f,x[1]*f,*y)for x,y in xy]
 gap,i,j=max([(1,None,None)]+[(a/d,i+1,j+1)for i,(l,u,a,b)in enumerate(z)
  for j,(r,v,c,d)in enumerate(z)if u<=r and a>d])
 # A nondecreasing piecewise linear witness through all rectangles
 steps={};m=min(a for l,u,a,b in z)
 for x in sorted({k for l,u,a,b in z for k in (l,u)}):
  m=max([m]+[a for l,u,a,b in z if u<=x]);steps[x]=m
 assert all(steps[l]<=b*gap+1e-9 and steps[u]>=a for l,u,a,b in z)
 return dict(s=math.sqrt(gap),pair=[i,j],knots=[[x,v/math.sqrt(gap)]for x,v in steps.items()])
def test(xy,drop=True):
 result=dict(proportional=common(xy))
 if len(xy)>=3:
  for key,pairs in [('forward',xy),('backward',[(y,x)for x,y in xy])]:
   result[key]={str(p):monotone(pairs,1+p/100)for p in [0,1,2,5,10]}
  if drop:result['delete']=[test(xy[:k]+xy[k+1:],False)for k in range(len(xy))]
 return result
def countdata():
 d={}
 for t in [0,1,2]:
  for study in ('Choi','Pruszynski','EGFR','EGFR_other'):
   pairs=[];details=[]
   for r in rows('counts'):
    if r['study']!=study:continue
    half=.05 if r['Plo']==r['Phi']else 0.
    P=(float(r['Plo'])-half,float(r['Phi'])+half)
    half=.05 if r['Blo']==r['Bhi']else 0.
    w=float(r['dB']or 0)*t+half
    B=(max(0,float(r['Blo'])-w),min(100,float(r['Bhi'])+w))
    pairs.append((P,B))
    details.append(dict(p=P,b=B,intersection=[max(0,P[0]+B[0]-100),min(P[1],B[1])],
     in_P_not_B=[max(0,P[0]-B[1]),min(P[1],100-B[0])],
     conditional=[max(0,1-(100-B[0])/P[0]),min(1,B[1]/P[0])],
     B_as_conditional=[P[0]*B[0]/100,P[1]*B[1]/100]))
   d[study+str(t)]=dict(details=details,**test(pairs))
 return d
if __name__=='__main__':save('counts',countdata())
