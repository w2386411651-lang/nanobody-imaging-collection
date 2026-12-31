"""Validation, including separate cell-level enumeration for the composition comparisons."""
import analysis as a,counts,check_counts
from analysis import *
from collections import Counter,defaultdict
from math import comb,prod
from decimal import Decimal
from fractions import Fraction
def checkinputs():
 p=read('source/past')
 assert Counter(t['same_DOI']for t in p)=={'0':8,'1':25,'':19}
 assert len(p)==52 and sum(int(t['same_Tm'])for t in p)==46
 assert sum(int(t['tail_unique'])for t in p)==47
 pairs=read('source/pairs')
 assert len(pairs)==len(units)==33
 assert all(float(t['mean'])==R[int(t['row118'])]['actual']and t['article']==R[int(t['row118'])]['group']for t in pairs)
 assert len(set(x['row118']for x in old))==119 and len(old)==131
 for t in old:
  if not t['row118']:continue
  r=R[int(t['row118'])]
  assert all(float(t[k])==r[k]for k in ('actual',M[0],M[1],M[3]))
  assert int(t['catalog_flag'])==int(r['group']=='T')
 assert sum(t['NBsTem']==t['actual'] for t in old)==62
 assert len(G['U59'])==59 and len(U)==26
def grab(f):
 s=io.StringIO()
 with contextlib.redirect_stdout(s):f()
 return json.loads(s.getvalue())
def crosschecks():
 d=grab(independent.main)
 for g,q in d['scores'].items():
  for m,r in q.items():
   key='AB'if g=='equal_source'else g
   z=sets(G[key],m,equal=g=='equal_source')
   assert all(abs(y-r[k])<2e-12 for y,k in zip(z,metrics))
 for q,k,w,y,*_ in roots():
  if q==1:assert abs(d['ties'][k]['weight_A']-w)<2e-12
 d=grab(check_counts.main)
 for t in read('counts'):
  if t['universe']not in ('all','equal_count')or t['model']!=M[0]or t['minus']not in ('-',M[1]):continue
  r=d['NBsTem_abs'if t['minus']=='-'else 'NBsTem_abs_minus_TEMPRO_abs']
  x=r['all_131_choose_13'if t['universe']=='all'else 'zero_62_choose_3_nonzero_69_choose_10']
  assert all(int(t[k])==x[h] for k,h in [('all','total'),('ge','at_least'),('eq','equal')])
 assert sum(int(z['cases'])for z in read('robust')if z['method']=='remove_C')==512
 assert all(t['stable_direction']=='1'for t in read('rounding'))
def cents(s):return int(Decimal(s)*100)
def check_composition():
 data=[];cells=[];ref=sorted(cents(r['actual'])for r in old)
 for k in [0,1,3,5,10]:
  h='all'if k==0 else 'catalog'if k==1 else f'catalog_q{k}'
  bucket=defaultdict(list)
  for r in old:
   t=cents(r['actual'])
   rank=Fraction(2*ref.index(t)+ref.count(t),2*len(ref))
   b=int(rank*k)
   bucket[(b,int(r['catalog_flag'])if k else '-')].append(r)
  for (g,t),z in sorted(bucket.items()):
   v=[cents(x['actual']) for x in z]
   cells.append((h,g+1,t,min(v)/100,max(v)/100,len(z),sum(not x['row118']for x in z)))
  for line in read('counts'):
   if line['universe']!=h:continue
   r1,r2=line['model'],line['minus']
   def loss(r):
    def err(m):return abs(cents(r[m])-cents(r['actual']))if m!='-'else 0
    return err(r1)-err(r2)
   exact=0;ways=1;pieces=[]
   for z in bucket.values():
    ds=list(map(loss,z));n=sum(not r['row118'] for r in z)
    ways*=comb(len(z),n)
    exact+=Fraction(sum(ds)*n,len(z))
    if k>=3 and n:
     pieces.append(Counter(map(sum,combinations(ds,n))))
   assert ways==int(line['all'])
   if k>=3:
    pooled=Counter({0:1})
    for hist in sorted(pieces,key=len):
     tmp=Counter()
     for i,u in pooled.items():
      for j,v in hist.items():tmp[i+j]+=u*v
     pooled=tmp
    cut=sum(loss(r)for r in old if not r['row118'])
    assert pooled[cut]==int(line['eq'])
    assert sum(pooled.values())==ways
    assert sum(n for d,n in pooled.items()if d>=cut)==int(line['ge'])
    assert sum(d*n for d,n in pooled.items())==exact*ways
   total=sum(map(loss,old));before=total/13100
   after=sum(loss(r)for r in old if r['row118'])/11800
   center=float((total-exact)/11800)
   data.append((h,r1,r2,before,after,center,before-after,before-center,center-after))
 save('composition','universe model minus initial final expected_final actual_reduction mean_reduction residual_reduction',data)
 save('cells','universe bin catalog_flag min_ref max_ref total omitted',cells)
if __name__=='__main__':
 checkinputs();crosschecks();check_composition()
 print('Verified 118 archived rows, 33 article correspondences, 64 metrics, 4 thresholds, 4 historical and 15 reference-stratified count comparisons.')
