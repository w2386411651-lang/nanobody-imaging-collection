"""Historical figure and table audit, run from this directory. No network access."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path('../../.research-deps').resolve()))
from evidence import *
from scipy.optimize import least_squares,linprog
from scipy.special import expit
pdf='source/PMC10864358.1.pdf'
assert hashlib.sha256(Path(pdf).read_bytes()).hexdigest()=='385157769844617637576d7907bfa69da3fb6d7c107bf9795526d134529b4d30'
ref={'SPR':[(2.37,.22),(.57,.02),(.84,.05),(.22,.01),(.53,.01)],
     'BLI':[(2.67,.57),None,(.47,.16),(.12,.03),(.24,.13)]}
seg={'1':(366,373),'5':(348,354),'6':(322,328),'7':(298,304),'13':(281,287)}
def save(name,rows):
 with open(name+'.csv','w',newline='',encoding='utf-8-sig')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def curve(X,b,k,s=1):
 X=np.array(X,dtype=float);out=np.zeros_like(X);pos=X>0
 out[pos]=b*expit(s*(np.log(X[pos])-np.log(k)))
 return out
def fit(rows,free):
 X,Y=np.array(rows).T
 def obj(p):return curve(X,*np.exp(p))-Y
 def jac(p):
  b,k,*a=np.exp(p);s=a[0]if a else 1.
  q=curve(X,1,k,s);z=-s*b*q*(1-q)
  return np.stack([b*q,z]+([-z*np.log(np.where(X>0,X/k,1))]if a else []),axis=1)
 candidates=[]
 for scale in [.25,1,4]:
  init=np.log([Y.max(),scale*np.median(X[X>0])]+([1.]if free else []))
  r=least_squares(obj,init,jac=jac,xtol=1e-13,ftol=1e-13,gtol=1e-13,max_nfev=1000)
  assert r.success
  candidates.append(r)
 r=min(candidates,key=lambda z:z.cost);p=np.exp(r.x)
 assert max(abs(c.x-r.x).max()for c in candidates)<.0001
 ss=2*r.cost;cov=np.linalg.inv(r.jac.T@r.jac)*ss/(len(X)-len(p))
 return p,float(np.sqrt(cov[1,1])*p[1]),float(ss)
def compatible(xl,xh,yl,yh):
 # 1/y=p/x+q. Intersecting each rectangle is equivalent to TWO linear inequalities.
 if min(yh)<=0:return False
 keep=yl>0
 A=np.vstack([np.column_stack([-1/xl,-np.ones(len(xl))]),np.column_stack([1/xh[keep],np.ones(keep.sum())])])
 b=np.r_[-1/yh,1/yl[keep]]
 sol=linprog([0,0],A_ub=A,b_ub=b,bounds=(0,None),options={'primal_feasibility_tolerance':1e-9})
 if sol.status==2:return False
 if not sol.success:raise ValueError(sol.message)
 assert max(A@sol.x-b)<2e-8
 return True
def bound(fn):
 lo,hi=0.,.25
 while not fn(hi):hi*=2
 for _ in range(23):
  q=(lo+hi)/2
  if fn(q):hi=q
  else:lo=q
 return [lo,hi]
def analyze_line(v,n,par):
 i,j,h,t=sc[n]
 a,b=axis(v,range(i,i+5),0,-2,1);c,d=axis(v,range(j,j+h),1,0,t)
 first,last=seg[n]
 assert all(np.linalg.norm(v[k][0][-1]-v[k+1][0][0])<.002 for k in range(first,last-1))
 g=np.vstack([v[k][0]for k in range(first,last)])
 x=10**((g[:,0]-b)/a);y=(g[:,1]-d)/c
 def test(e,lateral=True):
  u=10**(e/a)if lateral else 1
  return compatible(x/u,x*u,y-e/c,y+e/c)
 def fit_distance(p):
  def fn(e):
   u=10**(e/a)
   return (curve(x/u,*p)<=y+e/c).all() and (curve(x*u,*p)>=y-e/c).all()
  return bound(fn)
 return dict(vertices=len(x),width=v[first][2],xtick=a,yscale=c,
   xy=bound(test),y_only=bound(lambda e:test(e,False)),test={str(e):test(e)for e in [.1,.3,.7,1.4]},
   fixed_source=fit_distance(par[0]),variable_source=fit_distance(par[1]),
   sample=[[float(u),float(w)]for u,w in zip(x,y)])
def traces(v,data,tags):
 output=[];spread=[]
 for n in config:
  _,__,xt,yt,x0,dx,y0,dy,i,j,_=config[n]
  c,d=axis(v,yt,1,y0,dy)
  axisline=v[yt[0]-1][0]
  yl,yh=sorted((axisline[:,1]-d)/c);span=yh-yl
  for r,l,k,x,y,t,z in tracks(v,data,tags,n):
   ok=(x>=t[0])&(x<=t[-1]);x0=x[ok];y0=y[ok]
   inner=(y0>yl+.05/c)&(y0<yh-.05/c)
   assert np.allclose(np.diff(t),.1,rtol=0,atol=.00011)
   vals=[]
   for letter,w in zip(k+['mean'],np.column_stack([z,z.mean(1)]).T):
    e=np.interp(x0,t,w)-y0
    near=np.abs(w[np.clip(np.rint((x0-t[0])/.1).astype(int),0,len(t)-1)]-y0)
    wiggle=[np.interp(x0+p,t,w) for p in [-.1,0,.1]]+[w[np.clip(np.floor((x0-t[0])/.1).astype(int)+i,0,len(t)-1)]for i in [0,1]]
    er=np.maximum.reduce([np.min(wiggle,axis=0)-y0,y0-np.max(wiggle,axis=0),np.zeros_like(y0)])
    vals.append(dict(nAb=n,label=l,candidate=letter,n=len(x0),total=len(x),left=x0.min(),right=x0.max(),overlap_frac=np.ptp(x0)/np.ptp(t),median=np.median(abs(e)),rmse=np.sqrt(np.mean(e**2)),p95=np.quantile(abs(e),.95),median_near=np.median(near),median_unclipped=np.median(abs(e[inner])),median_slack=np.median(er)))
   output.extend(vals);best=min(vals,key=lambda row:row['median'])
   names={key:min(vals,key=lambda row:row[key])['candidate']for key in ['median','median_near','median_unclipped','median_slack','rmse','p95']}
   scl=100/span;ran=np.ptp(z,axis=1)*scl
   dif=abs(z[:,k.index(names['median'])]-z.mean(1))*scl if names['median']in k else np.full(len(t),np.nan)
   spread.append(dict(nAb=n,label=l,cols=' '.join(k),count=len(k),zero=float(l.split()[0])==0,nearest=names['median'],first_index=k.index(names['median'])+1 if names['median'] in k else 0,median_res=best['median'],margin=sorted(q['median']for q in vals)[1]-best['median'],span=span,range_med_pct=np.median(ran),range_p95_pct=np.quantile(ran,.95),abs_dev_med_pct=np.median(dif),abs_dev_p95_pct=np.quantile(dif,.95),**names))
 save('trace_errors',output);save('trace_summary',spread)
def main():
 data,tags,discrete=extract_sheet();v=list(strokes(pdf))
 points=[p for p in markers(pdf)if abs(p[2]-3)<.08 and abs(p[3]-3)<.08]
 assert len(points)==40
 traces(v,data,tags)
 other=dict(sheet(xlsx('45419'),'Supp Fig 3',20))
 fits=[];dots=[];out={}
 def match(assay,case,j,n,rows):
  target=ref[assay][j];pars=[]
  for free in (False,True):
   p,se,ss=fit(rows,free);pars.append(p)
   hit=[f'{a:.2f}'==f'{b:.2f}' for a,b in zip([p[1],se],target)]
   fits.append(dict(assay=assay,nAb=n,case=case,free=free,N=len(rows),printed=target[0],printed_se=target[1],midpoint=p[1],se=se,hit_value=hit[0],hit_se=hit[1],hit_both=all(hit),slope=p[2]if free else 1,scale=p[0],sse=ss))
  return pars
 for j,n in enumerate(config):
  base=146+5*j
  raw=[];changed=[];omit=[];means=[];blocks=[]
  pts=centers(v,points,n);seen=set()
  for r,(label,cols)in enumerate(tags[n]):
   x=discrete[r][col(base)]
   if x is None:
    assert float(label.split()[0])==0;continue
   yy=[discrete[r][col(base+i)]for i in range(1,4)if discrete[r][col(base+i)]is not None]
   assert len(yy)==len(cols)
   cell=col(base)+str(r+4);alt={'EQ9':.4096,'FA11':.016}.get(cell,x)
   raw.extend((x,u) for u in yy)
   if not x:continue
   if x==alt:omit.extend((x,u)for u in yy)
   changed.extend((alt,u)for u in yy);means.append((x,np.mean(yy)))
   blocks.append([x,min(yy),max(yy)])
   k=min(range(len(pts)),key=lambda i:abs(np.log(pts[i][0]/x)))
   assert k not in seen;seen.add(k)
   xp,yp,u,w,a,c=pts[k];dx=a*np.log10(xp/x);dy=c*(yp-np.mean(yy))
   dots.append(dict(nAb=n,label=label,columns=' '.join(cols),cell=cell,x=x,alternative=alt,n=len(yy),RU1=yy[0],RU2=yy[1],RU3=yy[2] if len(yy)==3 else '',avg=np.mean(yy),sd=np.std(yy,ddof=1),marker_x=xp,marker_y=yp,dx_pt=dx,dy_pt=dy,dx_alternative=a*np.log10(xp/alt)))
  assert len(pts)==len(seen)
  nz=[(x,y)for x,y in raw if x>0]
  pars=match('SPR','listed',j,n,nz)
  match('SPR','means',j,n,means)
  match('SPR','include_zero_if_present',j,n,raw)
  if n in ('1','6'):
   match('SPR','alternative',j,n,changed)
   match('SPR','omit_flagged',j,n,omit)
  z=analyze_line(v,n,pars)
  x,lower,upper=np.array(blocks).T
  z['pass_all_ranges']=compatible(x,x,lower,upper)
  z['range_expansion_RU']=bound(lambda e:compatible(x,x,lower-e,upper+e))
  out[n]=z
  if n!='5':
   m=53+3*j; b=[(other[k][col(m)],other[k][col(m+1)])for k in range(4,21)if isinstance(other[k].get(col(m)),float)]
   assert len(b)==7
   match('BLI','as_label',j,n,b);match('BLI','as_nM',j,n,[(u/1000,w)for u,w in b])
  print(n,z['vertices'],*(round(z[i][1],5)for i in ['xy','y_only','fixed_source','variable_source','range_expansion_RU']),flush=True)
 save('fit_comparisons',fits);save('markers',dots)
 Path('geometry.json').write_text(json.dumps(out,indent=1))
 print(len(dots),max(abs(x['dx_pt'])for x in dots),max(abs(x['dy_pt'])for x in dots))
if __name__=='__main__':main()
