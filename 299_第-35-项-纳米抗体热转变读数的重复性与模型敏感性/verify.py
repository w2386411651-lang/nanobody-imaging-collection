"""Independent arithmetic and consistency checks, plus post hoc MAE bound."""
from spread import *
from itertools import combinations
from decimal import Decimal,ROUND_HALF_UP
def check():
 L=load();Q=rows('labels.csv')
 X=rows('run_labels.csv')
 K=[q for q in Q if q['runs']=='2'and q['benchmark_tm']]
 assert len(set(v['benchmark_row']for v in K))==len(K)==33
 raw=lambda v,k:F(v[k])
 def rounded(t):
  return F(Decimal(t).quantize(Decimal('.01'),rounding=ROUND_HALF_UP))
 assert all(abs(raw(v,'refit_K')*100-(int(raw(v,'refit_K')*100)+F(1,2)))>F(1,100000)for v in K)
 assert all(rounded(v['file_mean'])==raw(v,'benchmark_tm')for v in K)
 movement=[abs(rounded(v['refit_K'])-raw(v,'benchmark_tm'))for v in K]
 order=lambda v:raw(v,'benchmark_tm')
 alt=lambda v:rounded(v['refit_K'])
 rev=[(u['row'],v['row'])for u,v in combinations(K,2)if (order(u)-order(v))*(alt(u)-alt(v))<0]
 for v in Q:
  ix=v['row'];selected=[x for x in X if x['row']==ix]
  assert len(selected)==int(v['runs'])
  for k in ['refit_C','refit_K']:
   assert abs(avg([raw(z,k)for z in selected])-raw(v,k))<F(1,10**10)
  assert abs(L[int(ix)-1]['avg']-raw(v,'refit_C'))<F(1,10**5)
 # Independently check covariance, sum of squares and sign table with exact fractions.
 Y=[];W=[];signs=Counter();sd4=[];sd2=[]
 for v in L:
  if 'b1'in v and 'b2'in v:
   a,b,c,d=[v[k]for k in ['a1','b1','a2','b2']]
   y=b-a;z=d-c
   Y.append(y);W.append(z)
   signs[(y>0,z>0)]+=1
   full=sum((u-vv)**2 for u,vv in combinations([a,b,c,d],2))/12
   two=(a+b-c-d)**2/8
   assert 6*full==4*two+y*y+z*z
   sd4.append(sqrt(full));sd2.append(sqrt(two))
 cov=(sum(x*y for x,y in zip(Y,W))-sum(Y)*sum(W)/len(Y))/(len(Y)-1)
 a=json.load(open('analysis.json'));s=json.load(open('spread.json'))
 assert abs(float(cov)-a['main']['cov'])<1e-12 and [signs[True,True],signs[False,False]]==[48,45]
 assert abs(avg(sd4)-s['quad']['mean'])<1e-12 and abs(avg(sd2)-s['run']['mean'])<1e-12
 Z=json.load(open('summary.json'))
 assert Z['single']['adopted']['n']==118
 assert len(rows('profiles.csv'))==568
 assert {v['row']for v in rows('stress.csv')}=={'65','69','71','76','80'}
 for v in rows('stress.csv'):
  assert abs(raw(v,'start_t')-raw(v,'best_t'))<F(1,1000)
 print(dict(n=len(K),total=float(sum(movement)),one=float(sum(movement)/640),two=float(sum(movement)/320),rev=rev))
if __name__=='__main__':check()
