"""Verification of vector traces only. Run from the study directory with an optional PDF argument."""
from pathlib import Path
import sys,hashlib
sys.path.insert(0,str(Path('../../.research-deps').resolve()))
pdf=Path(sys.argv[1]) if len(sys.argv)>1 else Path('source/PMC10864358.1.pdf')
assert hashlib.sha256(pdf.read_bytes()).hexdigest()=='385157769844617637576d7907bfa69da3fb6d7c107bf9795526d134529b4d30'
import pdfplumber
p=pdfplumber.open(pdf).pages[3]
lines=[l for l in p.lines if 285<l['x0']<350 and 60<l['top']<460]
curves=[l for l in p.curves if 285<l['x0']<350 and 60<l['top']<460 and l['stroke'] and not l['fill']]
import numpy as np
def extract():
 for n,y0 in zip([1,5,6,7,13],[115,187,261,333,406]):
  yticks=[l['top'] for l in lines if l['x0']<287 and abs(l['top']-y0)<3]
  xticks=[l['x0'] for l in lines if l['width']==0 and abs(l['top']-y0)<3 and l['height']<4]
  assert len(yticks)==1 and len(xticks)==5
  step=(max(xticks)-min(xticks))/4
  pts=np.array([v for l in curves if y0-54<l['top']<y0+4 for v in l['pts']])
  yield n,step,yticks[0],pts

def trip(step,z,pts,e=.7):
 x=10**((pts[:,0]-319)/step);r=10**(e/step);y=z-pts[:,1];c=x[-1]/r;cy=y[-1]+e
 a=(x/r)[:,None];b=(x*r)[None,:]
 ya=(y+e)[:,None];yb=(y-e)[None,:]
 mask=(a*r**2<b/r**2)&(b<c)&(ya>0)&(ya<yb)
 with np.errstate(divide='ignore',invalid='ignore'):
  w=(1/b-1/c)/(1/a-1/c)
  maxY=1/(w/ya+(1-w)/cy)
  diff=np.where(mask,yb-maxY,-np.inf)
  i,j=np.unravel_index(diff.argmax(),diff.shape)
  return i,j,len(x)-1,yb[0,j],maxY[i,j],diff[i,j]

def four(s,z,p,e):
 x=10**((p[:,0]-319)/s);y=z-p[:,1];r=10**(e/s)
 def cr(a,b,c,d):
  return ((b-a)/(c-a))*((d-c)/(d-b))
 xa=x[0]*r;xb=(x/r)[:,None];xc=(x*r)[None,:];xd=x[-1]/r
 ya=y[0]-e;yb=(y+e)[:,None];yc=(y-e)[None,:];yd=y[-1]+e
 mask=(xa<xb)&(xb*r*r<xc/r/r)&(xc<xd)&(ya+2*e<yb-2*e)&(yb<yc)&(yc+2*e<yd-2*e)
 with np.errstate(divide='ignore',invalid='ignore'):
  rx=cr(xa,xb,xc,xd);ry=cr(ya,yb,yc,yd)
  diff=np.where(mask,rx-ry,-np.inf)
  i,j=np.unravel_index(diff.argmax(),diff.shape)
 return 0,i,j,len(x)-1,rx[i,j],ry[i,j],diff[i,j]

def present(row):
 return ' '.join(str(int(v)) if k<len(row)-3 else f'{v:.7f}' for k,v in enumerate(row))
for n,s,z,p in extract():
 assert len(p)=={1:596,5:450,6:548,7:533,13:407}[n]
 print('nAb',n,'tick spacing',s,'zero row',z,'vertices',len(p))
 for e in (.1,.635,.7):
  t=trip(s,z,p,e);f=four(s,z,p,e)
  print('  tolerance',e,'triple',present(t),'quad',present(f))
  if e==.7:
   print('    u,v in pt',np.round(p[list(f[:4])],5).tolist())
  assert (t[-1]>0)==(n!=1 or e<.7)
  assert (f[-1]>0)==(n!=1 or e==.1)
 if n==1:
  # Numerical certificate for all independent rectangles at 0.7 pt, in page units
  x=10**((p[:,0]-319)/s); y=z-p[:,1]; u=10**(.7/s)
  fun=lambda x: 1/(.05750133/x+.01922861)
  worst=max(np.max(y-fun(x*u)),np.max(fun(x/u)-y))
  assert worst<.7
  print('  nAb1 witness, worst residual at horizontal tolerance 0.70 pt',worst)
