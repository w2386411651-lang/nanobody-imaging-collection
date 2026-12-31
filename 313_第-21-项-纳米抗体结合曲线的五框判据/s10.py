"""Check printed summary and plotted normalized response in Supplementary Figure S10."""
from geometry import *
from source.spr import sheet,col,xlsx
from scipy.optimize import minimize_scalar
from itertools import combinations
R=dict(sheet(xlsx('9166'),'Figure S10'))
def alt(x,y):
 from scipy.optimize import least_squares
 ok=np.isfinite(y);x=x[ok];y=y[ok]/np.max(y[ok])
 def res(p):
  b,k,h=np.exp(p);return b*x**h/(x**h+k**h)-y
 fits=[least_squares(res,[0,z,0],max_nfev=5000)for z in (0,1,3)]
 best=min(fits,key=lambda a:a.cost)
 if abs(best.x[1])>15 or not best.success or max(abs(t.x[1]-best.x[1])for t in fits)>.01:return None
 return float(9-best.x[1]/np.log(10))
def single(x,y):
 x=np.array(x);y=np.array(y);i=np.isfinite(y);x=x[i];y=y[i]
 def obj(logk):
  u=x/(x+np.exp(logk));b=np.dot(u,y)/np.dot(u,u)
  return np.sum((b*u-y)**2)
 opt=minimize_scalar(obj,bounds=(-20,20),method='bounded',options=dict(xatol=1e-10))
 assert opt.success and abs(opt.x)<16
 return 9-opt.x/np.log(10.)
def batches():
 for base,count,tag in [(89,5,'B_d2'),(100,3,'B_Tb'),(113,1,'C')]:
  if base==113:
   for m,n in [(1,'C_Tb'),(4,'C_d2')]:
    x=np.array([R[k]['A']for k in range(113,121)])
    y=np.array([[R[k][col(m+i)]for k in range(113,121)]for i in range(3)])
    yield n,'shown',x,y
   continue
  for end,case in [(base+7,'shown')]+([(108,'all')]if base==100 else []):
   x=np.array([R[k]['A']*1e9 for k in range(base,end)])
   values=np.array([[[R[k].get(col(1+j*3+l),np.nan)for l in range(3)]for k in range(base,end)]for j in range(count)])
   means=np.nansum(values,2)/np.maximum(np.isfinite(values).sum(2),1)
   means[np.isnan(values).all(2)]=np.nan
   yield tag,case,x,means
def main():
 data=json.loads(Path('coordinates.json').read_bytes());out=[]
 for n,case,x,y in batches():
  # Declare the alternate digitisation hypotheses separately.
  curve=data['S10_'+n];B=n[0]=='B'
  sx,sy=(4.39827587887,.8209579797)if B else(1.3999181591,.6624684805)
  p=np.array([single(x,z)for z in y])
  xn=np.tile(x,len(y));yn=100*y/y[:,[-1]]
  pooled=single(xn,yn.ravel())
  z=np.asarray(curve['x'])/sx;w=np.asarray(curve['y'])/sy
  pp=single(z,w)
  triples=[np.mean(p[list(c)])for c in combinations(range(len(p)),3)]
  assert min(x)>=0
  out.append(dict(panel=n,rows=case,experiments=len(p),values=p.tolist(),mean=p.mean(),sd=p.std(ddof=1),min3=min(triples),max3=max(triples),pool=pooled,shape_midpoint_check=pp))
  other=[alt(x,z)for z in y]
  out[-1]['free']=other
  out[-1]['free_mean']=float(np.mean(other))if None not in other else None
  out[-1]['free_sd']=float(np.std(other,ddof=1))if None not in other else None
  print(n,case,np.round(p,4),out[-1]['free_mean'])
 Path('s10_summary.json').write_text(json.dumps(out,indent=1))
if __name__=='__main__':main()
