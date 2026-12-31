"""Explicit compatible worlds under weaker constraints. Selected A bands at 100s only."""
from response import amounts,read,rows,save,margins
from shape import get
def construct(what,source='pdf'):
 # All variants use the central soluble normalization, an unchanged reference and positive readings.
 # A3 and A7 observed beta envelopes are matched to rank 8, except for 'rank7_bound'
 # where they are ONLY ceilings on rank 7 and cannot establish which curve is highest.
 e=dict(relax=6,rank7_bound=4,separate=4)[what]
 g={'rank7_bound':[(1,1),(1,1),(1,1)],'relax':[(1,1),(.96,.96),(.78,.78)],
    'separate':[(1,1),(1,.9),(1,.60)]}[what]
 records={'alpha':[],'beta':[]}
 for i,key in enumerate(('A0','A3','A7')):
  q=(1,.92,.70/.88)[i]
  for x,t in [(6.3,'aL'),(13,'aD'),(100,'bJ'),(200,'bU'),(400,'bE')]:
   if t in ('bJ','bU') and i:continue
   gain=g[i][int(t.startswith('b'))]
   u,v=get(key+t,source,220,e)
   if i and t=='bE' and what=='rank7_bound':x=200;u=0
   z=records['alpha'if t[0]=='a'else 'beta']
   z.append(dict(row=key+t,x=x*q,lo=max(0,u)/gain,hi=v/gain,gain=gain))
 for z in records.values():
  z.sort(key=lambda r:r['x'])
  for j,r in enumerate(z):
   lo=max(w['lo']for w in z[:j+1]);hi=min(w['hi']for w in z[j:])
   assert lo<=hi,(what,source,r,lo,hi)
   r['f']=(lo+hi)/2;r['observed']=r['f']*r['gain']
  assert all(a['x']<b['x']and a['f']<=b['f']for a,b in zip(z,z[1:]))
 return records
def alt():
 o={label:construct(label)for label in ('relax','rank7_bound','separate')}
 stats={}
 for d in ['A3','A7']:
  lo,hi=amounts(d)['M/C']
  def one(k):
   r=margins(d,k)
   return {'offset':k,'rank7_common_gain_max_if_sublinear':r['beta_half']/lo,
    'min_gain_from_alpha':r['alpha_same'],'if_g1_excluded':r['beta_half']<lo}
  vals=[one(k)for k in [-10,-9,-8,-7,-6,-5,0]+list(range(10,40))]
  stats[d]={'sections':vals,'g1_count':sum(v['if_g1_excluded']for v in vals),
     'joint_lower':max(v['min_gain_from_alpha']for v in vals),
     'joint_upper':min(v['rank7_common_gain_max_if_sublinear']for v in vals)}
 o['if_rank7']=stats
 return o
if __name__=='__main__':save('alternatives',alt())
