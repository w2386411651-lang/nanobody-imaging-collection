from audit import *
from collections import Counter
from decimal import Decimal as DD
def rows(s):return list(csv.DictReader(open(s+'.csv',encoding='utf-8-sig')))
def run():
 a=smallfmt(score(Y)[:56]).reshape(56,3,3,4)
 within=a.var(2).mean(1);between=a.mean(2).var(1);total=a.var((1,2))
 assert np.max(abs(within+between-total))<1e-12
 output('spread','model metric sd_9 sd_3means fraction_within ratio',[[N[i],k,total[i,j]**.5,between[i,j]**.5,within[i,j]/total[i,j],(total[i,j]/between[i,j])**.5]for i in range(56)for j,k in enumerate(keys)])
 agg=[];thresholds=[];db=[]
 for n in [47,53]:
  q=rows('limits'+str(n));cost={(v['metric'],v['A'],v['B']):v for v in rows('cost'+str(n))}
  for v in q:
   k=v['metric'];i=v['A'];j=v['B'];u=int(v['scale']);e=int(v['error'])
   z=[int(v[t]) for t in ['start','end','approx_min','approx_max']];c,d,l,h=z
   assert min(abs(t)for t in z)>e
   b=cost.get((k,i,j))
   assert bool(b)==(v['status']=='both') and (not b or b['lower']==b['upper'])
   minrows=int(b['upper']) if b else None
   tag='整批翻转'if c*d<0 else '仅部分翻转'if b else '方向固定'
   agg.append([n,k,i,j,tag,minrows,c/u,d/u,(l-e)/u,(h+e)/u,e/u])
   if n==47 and k=='rho':db.append([i,j,tag,minrows,c/u,d/u,(l-e)/u,(h+e)/u])
  for r in [0,5,10,20,50]:
   hi=lo=inside=0
   for v in q:
    if v['metric']!='rho':continue
    u=int(v['scale']);e=int(v['error']);l=int(v['approx_min']);h=int(v['approx_max'])
    ge=(min(-l,h)-e)*10000>r*u
    le=(min(-l,h)+e)*10000>r*u
    lo+=ge;hi+=le;inside+=int(ge and int(v['start'])*int(v['end'])>0)
   assert lo==hi
   thresholds.append([n,r/10000,lo,inside])
 output('分差界限','候选数 指标 甲 乙 结论 反转最少行数 原表甲减乙 整批换表甲减乙 最小分差外界 最大分差外界 单侧数值误差界',agg)
 output('thresholds','K threshold strict_both partial_only',thresholds)
 e=rows('ensembles');s=[t for t in e if t['metric']=='mae']
 assert len(s)==23 and sum(abs(float(t['saved_avg'])-float(t['pooled_3g_avg']))>1e-10 for t in s)==20
 assert all(float(t['sd_avg'])==0 and float(t['pooled_3g_sd'])>0 for t in s)
 assert len(rows('reproduction'))==816
 assert all(t['archive_sd_ok']=='1' and t['mean_ok']=='1' and t['repeats_sd_ok']=='0' for t in rows('supp3'))
 assert sum(t['agrees']=='0' for t in rows('supp4'))==1
 print(thresholds)
 print('mae peak',max((abs(float(t['saved_avg'])-float(t['pooled_3g_avg'])),t['series'],t['count'])for t in s))
 print('close',[(r[:4],r[4:])for r in db if r[0]=='GPR/esm1b'and r[1]=='SVR/esm1b'])
 print('cost distribution',[(k,sorted(Counter(r[5]for r in agg if r[0]==47 and r[1]==k and r[5]).items()))for k in ('rho','mae')])
if __name__=='__main__':run()
