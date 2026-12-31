"""Unit rescaling, exact zero variants and sensitivity checks."""
from fractions import Fraction as F
from pathlib import Path
from copy import deepcopy
import csv,itertools,json
from verify import audit,numerator,nonnegative
from exact import zero
def read(f):return json.loads(Path(f).read_bytes())
def run():
 D=read('data.json');R=read('results.json');M=read('raw.json')
 dx=deepcopy(D);w=deepcopy(R)
 for k,q in dx.items():
  q['x']=[str(F(x)*1000)for x in q['x']]
  for m in ('mix','single'):
   for term in w[k][m]['terms']:
    if term[0]=='inf':term[1]=str(F(term[1])/1000)
    else:term[0]=str(F(term[0])*1000)
 t=audit(dx,w,F(1,10**6));assert t['status']=='PASS',t['errors']
 q=read('horizontal.json');reports={}
 for name,o in q.items():
  d=D[name];x,l,u=[[F(h)for h in d[a]]for a in ('x','l','u')]
  lo,hi=map(F,[o['lo'],o['hi']])
  assert 0<=lo<hi<1 and hi-lo<F(1,10000000)
  z=[x[i]*(1-lo if F(a)>0 else 1+lo)for i,a in zip(o['idx'],o['w'])]
  a,b,k=map(F,o['curve'])
  assert b>0 and k>0
  for i,i0 in enumerate(x):
   assert a+b*(i0*(1-hi))/(k+i0*(1-hi))<=u[i]
   assert a+b*(i0*(1+hi))/(k+i0*(1+hi))>=l[i]
  for case,s in [(o,z)]+([(o['plain'],[x[i]for i in o['plain']['idx']])]if 'plain'in o else []):
   w0=list(map(F,case['w']))
   assert sum(w0)==0 and sum(c*a for c,a in zip(w0,s))>=0 and nonnegative(numerator(s,w0))
   gap=-sum(max(l[i]*c,u[i]*c)for i,c in zip(case['idx'],w0))
   assert gap>0
   if 'plain'in o and case==o['plain']:
    assert gap/sum(map(abs,w0))==F(case['guarantee'])

    comb=[sum(F(x0)*w1 for x0,w1 in zip(s0,w0))for s0 in itertools.product(*(M[name][i][2]for i in case['idx']))]
    assert len(comb)==81 and max(comb)==-gap
    reports[name]=dict(extrema=str(gap),all_negative=len(comb),col_sums=[str(sum(F(M[name][i][2][j])*c for i,c in zip(case['idx'],w0)))for j in range(3)])
 drops={};out=[];rows=[]
 for k,v in D.items():
  r=R[k]
  if '__omit_'in k and F(R[k.partition('__')[0]]['mix']['lo'])and not F(r['mix']['lo']):
   drops[k]=zero(*[[F(y)for y in v[h]]for h in ('x','l','u')],F(r['single']['terms'][0][0]))
  col=[k,len(v['x']),float(F(r['mono']['exact'])),float(F(r['concave']['exact'])),*[float(F(r[t][j]))for t in ['mix','single']for j in ('lo','hi')]]
  rows.append(col)
  if k not in M:continue
  loo=[(max(0.,float(F(a['mix']['lo']))),int(w.split('__omit_')[1]))for w,a in R.items()if w.startswith(k+'__omit_')]
  assert len(loo)==len(v['x'])
  out.append(col+list(min(loo))+[sum(t[0]>0 for t in loo),float(F(R[k+'__means']['mix']['hi']))])
 cols=['case','positions','mono','concave','mix_lo','mix_hi','single_lo','single_hi']
 for f,h,r0 in [('all.csv',cols,rows),('main.csv',cols+['lowest_delete_lo','row_deleted','positive_after_delete','means_mix_hi'],out)]:
  with open(f,'w',encoding='utf8',newline='')as fp:csv.writer(fp,lineterminator='\n').writerows([h,*r0])
 print(reports,list(drops))
 Path('controls.json').write_bytes((json.dumps(dict(scale_tests=len(D),zero_after_deletion=drops,integer_check=reports),indent=2)+'\n').encode())
if __name__=='__main__':run()
