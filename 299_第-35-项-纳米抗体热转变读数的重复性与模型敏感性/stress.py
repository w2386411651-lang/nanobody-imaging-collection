"""Expanded search and constrained profile for the five matched ratio rows."""
from transfer import *
def stress():
 z=load_npz();out=[];line=[]
 for q in rows('ratio.csv'):
  if q['use']!='ratio':continue
  i=q['id'];_,t,k,_,x,y,_=material(z,i)
  for g,p in ((0,'c'),(G,'k')):
   starts=[(t,k)]+[(u,h)for u in np.linspace(28,89,13)for h in [.05,.12,.35,1,4]]
   sols=[optimize(x,y,u,h,g)for u,h in starts]
   best=min(sols,key=lambda s:s['ss']);base=sols[0]
   assert abs(base['t']-float(q[p+'T']))<1e-5
   fixed_t=float(q['cT'])
   def cost(u,l):
    r=projection(x,y,u,np.exp(l),g)[0]
    return r@r
   def profile(u):
    ticks=np.linspace(np.log(.002),np.log(50.),61)
    vals=[cost(u,l)for l in ticks];lst=[min(vals)]
    for j in range(1,len(ticks)-1):
     if vals[j]<=min(vals[j-1],vals[j+1]):
      lst.append(minimize_scalar(lambda l:cost(u,l),bounds=(ticks[j-1],ticks[j+1]),method='bounded',options={'xatol':1e-9}).fun)
    return min(lst)
   fixed=profile(fixed_t)
   if q['row'] in ['65','71']:
    for u in np.linspace(54,68,71):
     line.append([i,q['row'],p,u,profile(u)/best['ss']])
   out.append([i,q['row'],p,base['t'],base['ss'],best['t'],best['ss'],sum(s['ok'] for s in sols),sum(s['ok']and abs(s['t']-best['t'])<.001 for s in sols),len(sols),fixed/best['ss']])
   print(i,p,round(best['t']-base['t'],5),out[-1][-3],round(out[-1][-1],5),flush=True)
 write('stress','id row scale start_t start_rss best_t best_rss converged at_best trials fixed_c_ratio',out)
 write('profiles','id row scale temp relative_rss',line)
if __name__=='__main__':stress()
