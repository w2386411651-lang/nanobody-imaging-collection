"""Sensitivity to catalogued alternative values. All losses in Celsius."""
from audit import *
alt={int(t['row131']):(D(t['archived']),int(t['core']))for t in read('source/alternate')}
def needed(base,gains):
 for i,x in enumerate(sorted(gains,reverse=True),1):
  base-=x
  if base<=0:return i
 return ''
def calc():
 for label,dropped in [('free13',False),('free29',True)]:
  def known(r):return r['NanoMelt']and not(dropped and states[int(r['row131'])]=='both')
  def diff(r,y):
   return (abs(D(r['NanoMelt'])-y)if known(r)else D(0))-abs(D(r['NBsTem'])-y)
  keys=[int(t['row131'])for t in raw]
  ref={i:diff(t,D(t['actual']))for i,t in zip(keys,raw)}
  base=sum(ref.values())
  assert base>0
  for g in ('core','catalog'):
   ids=[i for i,(v,k)in alt.items()if g!='core'or k]
   delta=[ref[i]-diff(raw[i-1],alt[i][0])for i in ids]
   good=[max(D(0),v)for v in delta]
   worst=base-sum(good);best=base+sum(max(D(0),-v)for v in delta)
   yield label,g,len(ids),base,base-sum(delta),worst,best,needed(base,good),float(worst/131),int(worst>0)
  ae=[abs(D(r['NanoMelt'])-D(r['actual']))for r in raw if known(r)]
  yield label,'additional_missing',len(ae),base,base-sum(ae),base-sum(ae),base,needed(base,ae),float((base-sum(ae))/131),0
if __name__=='__main__':
 out('sensitivity','set source movable original all_moved minimum maximum min_changes worst_per_row still_guaranteed',calc())
 print('Reference intervals and arbitrary additional gaps checked.')
