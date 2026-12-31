"""Historical LaM8 chart geometry only. Run from the study directory."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path('../../.research-deps').resolve()))
import numpy as np
import json,hashlib
from spr import sheet, xlsx, col
from shape import solve
sha='94ac46cc460981107df7cac8b05cbd8fcbd74e0f7fed80bd14cbf55c7f5e5fe2'
def load_data():
 f=xlsx('17836')
 assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
 rows=dict(sheet(f,"BLI - LaM8"))
 assert rows[1]['A']=='LaM8_NB_Experiment_1'
 ids=[rows[2][col(2*i)]for i in range(8)]
 assert rows[2]['Q']=='Temperature' and ids==[s+'2'for s in 'ABCDEFGH']
 z=np.array([[rows[r][col(i)]for i in range(18)]for r in range(3,7803)])
 assert len(rows)==7802 and (z[:,::2]==z[:,:1]).all() and (np.diff(z[:,0])>0).all()
 return z[:,0],z[:,1:16:2],ids
def evalset(Y,ids,extra):
 # Solve a relaxation on a growing subset, with the extrema to identify all compatible constants.
 n=len(Y)
 keep=set([0,n-1]+list(np.argmax(Y,0))+list(np.argmin(Y,0)))
 def test(e):
  for _ in range(n+1):
   key=sorted(keep)
   T={name:[(v,v)for v in Y[key,i]]for i,name in enumerate(ids)}
   q=solve(T,e,extra)
   if q is None:return None
   c,a=np.array(list(q['parameters'].values())).T
   active=a>0
   lower=((Y[:,active]-e-c[active])/a[active]).max(axis=1,initial=0.)
   upper=((Y[:,active]+e-c[active])/a[active]).min(axis=1,initial=1.)
   lower[0]=1.
   if extra:upper[-1]=0.
   u=np.minimum.accumulate(upper)
   diff=lower-u; i=int(np.argmax(diff))
   if diff[i]<1e-7:
    u[0]=1.
    if extra:u[-1]=0.
    err=float(abs(Y-u[:,None]*a-c).max())
    assert err<e+1e-7 and min(u)>=-1e-8 and max(np.diff(u))<1e-7
    return dict(parameters=q['parameters'],profile=u.tolist(),max_residual=err)
   j=int(np.argmin(upper[:i+1]))
   assert not {i,j}<=keep
   keep.update([i,j])
  raise ValueError
 lo=0.;hi=1.
 assert test(hi) is not None
 for _ in range(23):
  m=(lo+hi)/2
  if test(m) is None:lo=m
  else:hi=m
 assert test(lo) is None
 out=test(hi+1e-7)
 assert out is not None
 return dict(bracket_nm=[lo,hi+1e-7],relaxation_indices=sorted(map(int,keep)),witness=out)
def run():
 t,s,ids=load_data()
 out=dict(sha256=sha,sheet='BLI - LaM8',signals='B D F H J L N P',series=ids,time0_near=960.02,tests={})
 for start in (100,0):
  for num in (7,1+(300-start)*5):
   grid=960.02+np.linspace(start,300,num)
   idx=np.array([int(np.argmin(np.abs(t-x)))for x in grid])
   x=s[idx]
   k=f'{start}_{num}'
   v=dict(source_rows=(idx+3).tolist(),first=float(t[idx[0]]),last=float(t[idx[-1]]),max_time_distance_to_grid_s=float(max(abs(t[idx]-grid))))
   for extra in (False,True):
    q=evalset(x,ids,extra)
    v['offset'if extra else 'zero']=q
    print(k,extra,q['bracket_nm'],len(q['relaxation_indices']),flush=True)
   out['tests'][k]=v
 assert np.all(np.diff(out['tests']['100_1001']['source_rows'])==1)
 assert np.all(np.diff(out['tests']['0_1501']['source_rows'])==1)
 # Post hoc illustration retained separately from the numerical thresholds.
 e=.0075
 r=np.array([5303,5619,6303])
 assert set(r)-set(out['tests']['100_7']['source_rows'])=={5619}
 z=s[r-3][:,[0,6]]
 num=z[0]-z[1];den=z[0]-z[2]
 bot=(num-2*e)/den;top=(num+2*e)/den
 assert bot[0]>top[1] and min(den)>2*e
 assert out['tests']['100_7']['offset']['witness']['max_residual'] < e
 out['example']=dict(halfwidth_nm=e,rows=r.tolist(),columns=['B','N'],time_s=t[r-3].tolist(),values_nm=z.tolist(),B_min=float(bot[0]),N_max=float(top[1]),lower_bound_nm=float(abs(num[0]*den[1]-num[1]*den[0])/2/den.sum()))
 Path('bli_results.json').write_text(json.dumps(out,indent=1,ensure_ascii=False)+'\n',encoding='utf8')
if __name__=='__main__':run()
