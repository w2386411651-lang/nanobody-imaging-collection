"""A conditional deterministic stress test at 0.0005 absorbance units for the five primary hits."""
from paths import read,unpack,F,Path,dump
from refine import coords
from cert import Series,require
R=F(1,2000)
def series(x,l,u):return Series(dict(x=list(map(str,x)),l=list(map(str,l)),u=list(map(str,u))))
def compute(src):
 from classic import mixture
 k='A_G3a_3_B'
 x,l,u=coords(src[k],(8,9),False)
 ends=[mixture(x,[v+(R if i!=1 else d*R)for i,v in enumerate(l)],[v-R for v in u])for d in (-1,1)]
 k='A_T4_1_C'
 shift=[-1,0,0,-1,1,-1,1,0,-1,1]
 y=[[q,h,[str(F(v)+F(49,100000)*s)for v in vals]]for (q,h,vals),s in zip(src[k],shift)]
 flip=mixture(*coords(y,(5,),False))
 def witness(z):return {v:z[v]for v in ('hi','base','terms')}
 dump('rounding_proof.json',dict(ends=list(map(witness,ends)),shift=shift,flip=witness(flip)))

def check(src,est,tabs,proof):
 assert __debug__
 dist=max(abs(F(y)-round(F(y)*1000)/F(1000))for r in src.values()for x,h,c in r for y in c)
 assert dist<=F(2,10**16)
 hits={k:t['mix']for k,t in est.items()if t['mix']['status']=='split'}
 elementary=[k for k,t in hits.items()if F(t['H'][0])>2*R]
 assert set(hits)-set(elementary)=={'A_G3a_3_B','A_T4_1_C'} and len(elementary)==3
 def separation(k,s,excepted=()):
  t=tabs[k]
  return min(F(v['mix']['lo'])for key,v in t.items()if key!=s and key not in excepted and len(unpack(key))==len(unpack(s)))-F(t[s]['mix']['hi'])-2*R
 k='A_G3a_3_B'
 assert separation(k,'7')>0 and separation(k,'8,9',['7,9'])>0
 x,l,u=coords(src[k],(8,9),False)
 assert min(b-a for a,b in zip(l,u))>2*R
 v=tabs[k]['7,9']['mix'];w=list(map(F,v['weights']))
 assert w[1]<0
 margins=[]
 assert len(proof['ends'])==2
 for d,a in zip((-1,1),proof['ends']):
  # Compare to the competing lower bound at the *same* value of the shared second lower endpoint.
  b=series(x,[q+(R if i!=1 else d*R) for i,q in enumerate(l)],[q-R for q in u])
  hi=F(a['hi']);b.upper('mix',a,hi)
  lower=F(v['lo'])-R+R*(1+d)*abs(w[1])/sum(map(abs,w))
  assert lower>hi
  margins.append(str(lower-hi))
 k='A_T4_1_C';r=src[k];shift=[q*F(49,10**5)for q in proof['shift']]
 assert len(shift)==len(r) and max(map(abs,shift))+dist<R
 assert separation(k,'5,6')>0
 y=[[x,h,[str(F(v)+s)for v in vals]]for (x,h,vals),s in zip(r,shift)]
 for t,rr in zip(y,r):
  assert all(round(F(a)*1000)==round(F(b)*1000) for a,b in zip(t[2],rr[2]))
 flip=proof['flip'];b=series(*coords(y,(5,),False))
 hi=F(flip['hi']);b.upper('mix',flip,hi)
 diff=[]
 for i in range(len(y)):
  if i==5:continue
  b=series(*coords(y,(i,),False))
  v=tabs[k][str(i)]['mix'];w=list(map(F,v['weights']))
  val=-sum(max(q*a,q*c)for q,a,c in zip(w,b.l,b.u))/sum(map(abs,w))
  b.dual(val,v)
  assert val>hi
  diff.append(str(val-hi))
 out=dict(radius=str(R),max_decimal_diff=str(dist),basic=elementary,shared_endpoint='A_G3a_3_B',
          shared_comparison_gaps=margins,nesting_counterexample=k,new_best=[5],retained_pair=[5,6],gap=min(map(float,map(F,diff))))
 dump('resolution.json',out);print(out)
if __name__=='__main__':
 import sys
 src={k:r for k,r in read('source/cftr').items()if k.startswith('A_')}
 if '--construct'in sys.argv:compute(src)
 check(src,read('estimates')['main_raw'],read('proof/main_raw'),read('rounding_proof'))
