"""Common reference choices for all three metrics. See proof.md section 5."""
from radius import *
def run():
 out=[]
 for k,v in I.items():
  h=[r for r in read('radius')if r['scope']==k]
  r=next(r for r in h if r['metric']=='r')
  u=int(r['hi_units']);l=int(r['lo_units'])
  assert u==l+1 and min(l-int(f['hi_units'])for f in h if f!=r)>0
  upper=[]
  for i in v:
   _,_,x,z=data[i]
   sr=cmp(n*x-F[A][0],n*z-F[B][0],p,q)
   assert sr==sign(x-z)!=0
   if sr<0:upper.append(i)
  assert worst(v,'r',l)==1 and all(worst(v,m,u)<0 for m in ('r','mae','rmse'))
  for t in [l,u,S//5,2*S//5]:
   y0,Y2=F['y'];xy={g:F[g][2]for g in (A,B)}
   ae={g:F[g][3]for g in (A,B)};se={g:F[g][4]for g in (A,B)}
   for i in v:
    x,z,s,h=data[i]
    f=max(x,z)+t if i in upper else min(x,z)-t
    y0+=f-x;Y2+=f*f-x*x
    for g,val in ((A,s),(B,h)):
     xy[g]+=(f-x)*val;ae[g]+=abs(f-val)-abs(x-val);se[g]+=(f-val)**2-(x-val)**2
   c,e=[n*xy[g]-y0*F[g][0]for g in (A,B)]
   vals=[(c/D(p).sqrt()-e/D(q).sqrt())/D(n*Y2-y0*y0).sqrt(),D(ae[B]-ae[A])/n/S,(D(se[B]).sqrt()-D(se[A]).sqrt())/D(n).sqrt()/S]
   dirs=[cmp(c,e,p,q),sign(ae[B]-ae[A]),sign(se[B]-se[A])]
   assert dirs==[worst(v,m,t)for m in ('r','mae','rmse')]
   out.append([k,'lo'if t==l else 'hi'if t==u else 'example',f'{D(t)/S:.13f}',*[f'{h:.20f}'for h in vals],*dirs,ids(upper)])
 save('joint','scope case extra r_gap mae_gap rmse_gap r_sign mae_sign rmse_sign upper_rows',out)
 print('Shared witnesses for simultaneous reversals in all three scopes verified.')
if __name__=='__main__':run()
