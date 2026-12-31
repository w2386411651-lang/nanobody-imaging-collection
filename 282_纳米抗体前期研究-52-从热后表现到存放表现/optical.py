"""Raw OD versus within-series ratios. Shared denominator throughout the five nonbaseline positions."""
from orders import *
import math
def response(i,k,e,caps):
 a,b=D['O',i][k]
 if caps:
  r=next(x for x in read('opt')if int(x['pos'])==i and x['series']==k)
  a,b=Q(r['err_top']),Q(r['err_bottom'])
 return float(a-e),float(b+e)
def ratio(i,k,e,cap,larger):
 # As the positive distances from zero decrease, larger values require a higher numerator and lower reference.
 u=response(i,k,e,cap)[not larger];d=response(1,k,e,cap)[larger]
 assert d<u
 return u,d
def run():
 coords=[];out=[];contrasts=[]
 z,t,l,h=map(float,axis('O'))
 for cap in (False,True):
  for e in ((0,2,5,10) if not cap else (2,)):
   typ='bars'if cap else 'outline'
   for i in range(2,7):
    for k in 'AB':
     m=float(mid(D['O',i][k]));r=float(mid(D['O',1][k]))
     a,b=response(i,k,e,cap)
     u,d=ratio(i,k,e,cap,False);v,c=ratio(i,k,e,cap,True)
     coords.append((typ,e,i,k,dec((z-m)*h/(z-t)),dec((z-e-b)*h/(z-t)),dec((z+e-a)*h/(z-t)),dec(100*(z-m)/(z-r)),dec(100*(z-e-u)/(z-e-d)),dec(100*(z+e-v)/(z+e-c))))
   for a,b in ('AB','BA'):
    raw=[];norm=[];rt=[];ztest={z-e,z,z+e}
    for i in range(2,7):
     u,d=ratio(i,a,e,cap,False);v,c=ratio(i,b,e,cap,True)
     def f(x,u=u,d=d,v=v,c=c):return 100*((x-u)/(x-d)-(x-v)/(x-c))
     cand={z-e,z+e}
     if u-d!=v-c:
      q=math.sqrt(u-d);w=math.sqrt(v-c);xx=(q*c-w*d)/(q-w)
      if z-e<=xx<=z+e:cand.add(xx)
     ztest.update(cand)
     floor=min(f(x)for x in cand)
     raw.append((v-u)*h/(z-t+2*e));norm.append(floor);rt.append(f)
     contrasts.append((typ,e,i,a,b,dec((v-u)*h/(z-t+2*e if v>=u else z-t-2*e)),dec(floor)))
    L=max([0]+norm)/2;H=min(max([0]+[f(x) for f in rt])for x in ztest)/2
    assert abs(L-H)<1e-10
    out.append((typ,e,a,b,sum(x>0 for x in raw),dec(max([0]+raw)/2),sum(x>0 for x in norm),dec(L),dec(H)))
 put('optical.csv','source px pos series od od_low od_high retention low high',coords)
 put('optical_diff.csv','source px pos a b min_ab_od min_ab_pp',contrasts)
 put('optical_loss.csv','source px first second reverse_od loss_od reverse_ratio loss_pp feasible_pp',out)
if __name__=='__main__':run()
