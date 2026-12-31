from model import *
from concurrent.futures import ProcessPoolExecutor
def run(i):
 v=Case(i);grid=[1,.5,2]+[float(k)for k in np.exp2(np.arange(-7,8)/8)if k!=1]
 out=dict(id=i)
 for name in ['full','sel','nine']:
  a=getattr(v,name)
  out['old'+name]=v.sweep(a,[1])
  out[name]=v.sweep(a,grid)
 u=Case(i,True);out['fixed']=u.sweep(u.full,grid)
 return out
if __name__=='__main__':
 out=[]
 with ProcessPoolExecutor(max_workers=6)as pool:
  for v in pool.map(run,range(1,95)):
   if v['id']%10==0:print(v['id'],flush=True)
   out.append(v)
 for key in list(out[0])[1:]:
  valid=[v for v in out if all(v[key])]
  width=[v[key][1]['m']-v[key][0]['m']for v in valid]
  print(key,len(valid),np.median(width),sum(w>=2 for w in width))
 Path('grid.json').write_text(json.dumps(out,separators=(',',':'),allow_nan=False),encoding='utf8')
