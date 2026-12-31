"""Refine any price search with an uncertified lower bound, independently recheck it."""
import engine as e,classic as c
from fix import *
from refine import repair
import numpy as np
orig=c.negative_min
def fine(w,t):
 # Resolve minima approaching the large K boundary. All results still require exact verification.
 grid=np.unique(np.r_[0.,np.geomspace(max(1.e-20,t[0]*1.e-9),1.,700),1.-np.geomspace(1e-13,1.,700),np.linspace(.01,.99,150)])
 vals=(w[:,None]/(t[:,None]+(1-t[:,None])*grid)).sum(axis=0)
 i=int(vals.argmin());v,p=vals[i],grid[i]
 for i in np.flatnonzero((vals[1:-1]<vals[:-2])&(vals[1:-1]<=vals[2:]))+1:
  if vals[i]>1e-7:continue
  r=c.minimize_scalar(lambda z:(w/(t+(1-t)*z)).sum(),bounds=[grid[i-1],grid[i+1]],method='bounded',options={'xatol':1.e-16})
  if r.fun<v:v,p=r.fun,r.x
 return v,p
def run():
 files=sorted(Path('proof').glob('*.json'))
 log=read('repairs');steps={}
 c.negative_min=e.negative_min=fine
 for p in files:
  tag=p.stem;mode=tag.split('_')[1]
  if not log[tag]:continue
  src=table(tag.split('_')[0]);d=read('proof/'+tag);count=0;maxwidth=0
  for label in log[tag]:
   k,s=label.split(':')
   rows=coords(src[k],unpack(s),mode=='mean')
   entry=d[k][s]
   v=(e.nonnegative if mode=='base'else c.mixture)(*rows)
   if mode=='raw':
    a=entry['single']
    if F(v['hi'])>F(a['hi']):v.update({q:a[q]for q in ('hi','base','terms')})
   mend({'mix':v},rows,mode)
   repair(v,*rows,mode=='base')
   if F(v['hi'])-F(v['lo'])<F(entry['mix']['hi'])-F(entry['mix']['lo']):
    entry['mix']=v;count+=1
   if mode=='raw':
    a=entry['single'];a['lo']=str(max(F(c.single(*rows)['lo']),F(entry['mix']['lo'])))
   maxwidth=max(maxwidth,float((F(v['hi'])-F(v['lo']))/(max(rows[2])-min(rows[1]))))
  print(tag,count,maxwidth,flush=True);steps[tag]=count
  dump(str(p),d)
 dump('estimates.json',{p.stem:calc(p.stem)for p in files})
 dump('refined.json',steps)
if __name__=='__main__':run()
