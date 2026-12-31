"""Locked upper endpoints compared against a fixed grid and prior empirical seeds."""
from certify import *
import csv
def subset(v,ix):
 return {k:([val[i]for i in ix] if k in ('x','y')else val)for k,val in v.items()}
def gridtest(panel,hi,h,grid):
 grid=sorted(set(grid))
 panel.set(hi)
 g=max((x for x in grid if x<=h),default=None)
 f=min((x for x in grid if x>=h),default=None)
 cuts=[]
 for k,x in enumerate([g,f]):
  if x is None:continue
  kind,w=panel.oracle(x)
  if kind=='yes':return dict(witness=w)
  if kind!='cut' or w.upper!=bool(k):return dict(unresolved=True)
  cuts.append(w.emit(x))
 return dict(cuts=cuts)
def run():
 rec=data();B=json.loads(Path('bounds.json').read_bytes())
 R=json.loads(Path('source/reference.json').read_bytes())
 M=json.loads(Path('monotone.json').read_bytes())
 out={};rows=[]
 for name,v in rec.items():
  q=Profile(v);e=v['e'];b=B[name]
  d=out[name]={'drop':{}}
  for model,r in b.items():
   ids=support(r['proof'])
   d['drop'][model]={}
   for i in sorted(ids):
    part=Profile(subset(v,sorted(ids-{i})))
    kind,w=part.decide(r['lo'],model=='unit')
    if kind!='yes':raise ArithmeticError((name,i,model,kind))
    d['drop'][model][str(i)]=w
  grid=[i/40 for i in range(10,140)]
  ref=R.get(name,{'seed':1.})
  seeded=grid+[ref.get('seed',1.1),1.,1.2,1.5,.9,.8,.6,2.,2.5,3.,.4]
  a=b['hill'];u=b['unit']
  statuses=[]
  for tag,arr in [('even',grid),('seeded',seeded)]:
   res=d[tag]=gridtest(q,a['hi'],a['witness']['h'],arr)
   statuses.append('fit' if 'witness'in res else 'excluded' if 'cuts'in res else 'unknown')
  if a['hi']<=e:
   d['main']=gridtest(q,e,a['witness']['h'],grid)
  else:
   assert a['lo']>e
   d['main']=dict(excluded_by_continuous_bound=True)
  def verdict(z,t):
   return 'fit'if t>=z['hi']else 'excluded'if t<=z['lo']else 'unknown'
  info=[verdict(z,e*f) for f in (.5,1,2) for z in (a,u)]
  unit='pt' if name.startswith(('met','S10','SPR'))else 'px'
  rows.append([name,len(v['x']),unit,e,M[name]['infimum'],a['lo'],a['hi'],u['lo'],u['hi'],len(support(a['proof'])),*statuses,*info])
  print(name,*statuses,*info)
 dump('extra.json',out)
 # Effective power for the nominal h=1 at uncertain calibration on C
 # is maximized at 149.5 px per decade. Export its unit-power certificates.
 alt=json.loads(Path('source/masks.json').read_bytes())
 alt={k:dict(v,decade=149.5)for k,v in alt.items()if k.startswith('ben_C')}
 results={k:Profile(v).bracket(2,True)for k,v in alt.items()}
 for k,b in results.items():
  print(k,b['lo'],b['hi'],[''.join(t for i,t in c['endpoints'])for c in b['proof']['cuts']])
 dump('scale.json',results)
 with open('panels.csv','w',newline='',encoding='utf8')as f:
  csv.writer(f,lineterminator='\n').writerows([['id','n','units','e','monotone_inf','hill_lo','hill_hi','unit_lo','unit_hi','hill_support','even_at_hi','seeded_at_hi','half_hill','half_unit','primary_hill','primary_unit','twice_hill','twice_unit'],*rows])
if __name__=='__main__':run()
