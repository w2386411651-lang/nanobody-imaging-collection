"""Support checks for plateaus, overlap, vertical scale and perturbation budgets."""
from orders import *
def run():
 q=[]
 for p,f,c in [('F','axes',1),('J','other_axes',100),('O','opt_axes',1),('WA','wang_axes',100),('WB','wang_axes',100)]:
  for r in read(f):
   if p[0]=='W'and p[1]!=r['panel']:continue
   v=Q(r['level'])*c;y=Q(r['y'])
   z,t,l,h=axis(p);w=z-(v-l)*(z-t)/(h-l)
   assert abs(w-y)<1
   q.append((p,dec(v),dec(y),dec(w),dec(w-y),r.get('flag','')))
 put('ticks.csv','panel scaled_label observed_y expected_y residual_px flag',q)
 rows=[]
 for nm in main:
  b=cases[nm]
  for e in (0,2):
   m=losses(b,e)
   for d in (Q(1,2),1,2,5):
    # extra tolerance in percentage points, at the most permissive common scale
    vs={o:max(Q(0),max(u)-d)for o,u in m.items()}
    rows.append((nm,e,dec(d),dec(min(vs.values())),dec(max(vs.values())),sum(x==0 for x in vs.values())))
 put('fixed_pp.csv','case px pp best constant compatible',rows)
 # All series allowed to move by the same extra width. Visible cap extensions only when wider.
 wide=[]
 for nm,w in [('F',90),('J',20),('WA',10),('WB',10),('WA',32),('WB',32)]:
  b=cases[nm];ext={}
  if nm=='J':
   for r in read('other_notes'):
    ext[int(r['pos']),r['series']]=[Q(r[k])for k in ('upper_cap_y','lower_cap_y')if r[k]]
  if nm.startswith('W'):
   for r in read('wang'):
    if r['panel']==nm[1]:ext[int(r['pos']),r['series']]=[Q(r[k])for k in ('err_top','err_bottom')if r[k]]
   for i in ([3]if nm=='WA'else [2,3,4,6]):
    ext[i,'A']=ext[i,'B']=ext[i,'A']+ext[i,'B']
  z,t,l,h=axis(nm)
  def penalty(o):
   v=Q(0)
   for u in b:
    r={k:(min([a-w]+ext.get((u[1],k),[])),max([b0+w]+ext.get((u[1],k),[])))for k,(a,b0)in D[u].items()}
    for a,b1 in itertools.combinations([k for k in o if k in r],2):v=max(v,r[b1][0]-r[a][1]-4)
   return v*(h-l)/(z-t+4)/2
  pen=[penalty(o)for o in seq(b)]
  for name,v in [('best',min(pen)),('constant',max(pen))]+[(name,penalty(o))for name,o in roles(nm)]:
   wide.append((nm,w,dec(w*(h-l)/(z-t)),name,dec(v)))
 put('wide.csv','case floor_px nominal_pp model loss',wide)
 # Point estimates of scores with interval-order stress; these are not confidence intervals.
 rows=[]
 for nm,f,width in [('F','Tm','0.1'),('J','half_life','plus_minus')]:
  panel=cases[nm];a={}
  for r in read('transitions'if nm=='F'else 'tableI'):
   if r['series']not in comps(nm):continue
   v=Q(r[f]);d=Q(r.get(width,width));a[r['series']]=(v-d,v+d)
  for o in seq(panel):
   if all(a[x][0]<=a[y][1]for x,y in itertools.combinations(o,2)):
    rows.append((nm,f,width,oid(o),dec(max(losses(panel,2)[o]))))
 put('score_intervals.csv','case model radius order max_loss',rows)
if __name__=='__main__':run()
