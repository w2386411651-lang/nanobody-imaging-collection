"""Supplementary baseline sensitivity for T32. Orientation is sign reversed as in reader.py."""
from cert import *
from copy import deepcopy
def run(p):
 z=list(map(F,p['rows'][0][2]));results={}
 for md in MODES:
  m=Model(p,'main',md);i={j:y for x,j,y in m.rows}
  def active(j):
   y,w=i[j],i[34]
   pairs=[(max(y),min(w))]if md=='all'else zip(y,w)if md=='file'else zip(sorted(y),sorted(w))
   return [(a-m.e+m.b,b+m.e+m.b)for a,b in pairs]
  A,B=max(active(33),key=lambda q:(2*q[0]-q[1]-m.b)/(q[1]-q[0]))
  C,E=min(active(37),key=lambda q:(q[1]-m.b-(q[0]-m.b)/100)/(q[0]-q[1]))
  p1,p2=B-A,C-E
  assert 0<p1<p2
  slope=1/p1-F(99,100)/p2;assert slope>0
  b0=((2*A-B)/p1-(E-C/100)/p2)/slope
  assert min(A,C)>b0
  # ln 100 < 7 ln 2. Derivative of lower minus upper is strictly positive for h>=1.
  assert 2*(A-b0)/p1>F(7,100)*(C-b0)/p2
  s=(2*A-B-b0)/(100*p1);assert s>0
  assert s==(E-b0-(C-b0)/100)/(100*p2)
  # Supply b0 in a copy via the fixed baseline input. D and all positive rows remain unchanged.
  q=deepcopy(p);q['rows'][0][2]=[str(b0)]*3
  model=Model(q,'main',md)
  assert model.D==m.D and model.e==m.e and model.b==b0
  assert model.box(ONE,ONE)==(s,s,False,False)
  assert max(z)-m.e<b0<min(z)+m.e
  assert (b0<mean(z))if md=='rank'else(b0>max(z))
  results[md]=dict(bounds=[A,B,C,E],min_b=b0,change=b0-mean(z),K_at_min=1/s)
  print(md,float(b0),float(b0-mean(z)),float(1/s),flush=True)
 dump('zero',dict(raw_oriented=z,avg=mean(z),D=m.D,e=m.e,allowed=[max(z)-m.e,min(z)+m.e],thresholds=results))
if __name__=='__main__':run(get('panels')['T32'])
