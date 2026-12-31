from profile_pairs import *
from collections import Counter
from statistics import median
def pcent(x):return round(100*float(x),8)
def counts(rows,d):
 c=Counter(verdict(z,d)for z in rows)
 return dict(total=len(rows),**{k:c[k]for k in ['null','right','left','sensitive','both','none']})
def sources(k):
 return {'A':'CFTR','X':'S11','Y':'S11','Z':'Image'}[k[0]]
def comparison():
 alt=json.loads(Path('alt_null.json').read_bytes())
 data=json.loads(Path('thresholds.json').read_bytes())
 out=[];null=[];counts_table=[];groups=[];profiles=[];errs=[];used=set()
 def label(arr):return [str(a)+'*'if b else str(a)for a,b in arr]
 for s in ('native','field','pool'):
  for k,grp in data[s].items():
   typ=sources(k)
   ctrl=[rec['d']for rec in grp.values()if rec['type']=='null']
   c=max(value(rec[4][1])[0]for rec in ctrl)
   for key,rec in grp.items():
    ds=rec['d'];tag=k+'/'+key
    if s!='pool'and key!='all':
     errs.append(abs(float(value(ds[4][1])[0])-alt[tag]));used.add(tag)
    if rec['type']=='null':
     alt0=data['means'][k][key]['d'][4] if s=='native'else data['pool'][k][key]['d'][4][1]
     if s!='pool':
      null.append(dict(source=typ,group=k,pair=key,main_pct=pcent(value(ds[4][1])[0]),alternative_pct=pcent(value(alt0)[0]),diff_pp=pcent(value(alt0)[0]-value(ds[4][1])[0]),**{'at'+str(int(100*d)):verdict(ds,d)for d in TOL}))
    for j,m in enumerate(MODE):
     def row(j,n):return pcent(value(ds[j][n])[0])
     out.append(dict(dataset=s,source=typ,group=k,pair=key,kind=rec['type'],gain=m,
        free_left=row(j,0),free_same=row(j,1),free_right=row(j,2),fixed_left=row(j+3,0),fixed_same=row(j+3,1),fixed_right=row(j+3,2),
        **{'at'+str(int(100*d)):verdict(ds,d,j)for d in TOL}))
   for j,m in enumerate(MODE):
    ctrl_thresh=sorted(value(rec[j+3][1])for rec in ctrl)
    q,p=ctrl_thresh[-1]
    above=q+F(1,10**6)
    if 'all'in grp:
     ds=grp['all']['d']
     upper=min(value(a)for a in ds[j][:2])
     lower=value(ds[j+3][2])
     upper_ind=min(min(value(a)for a in v['d'][j][:2])for v in grp.values()if v['type']=='paired')
     lo=max(lower,(q,p))
     def valid(ceil):return lo<ceil
     groups.append(dict(group=k,gain=m,controls=len(ctrl),control_pct=pcent(q),control_open=p,
       right_pct=pcent(lower[0]),right_open=lower[1],any_nonright_pct=pcent(upper[0]),nonright_open=upper[1],single_nonright_pct=pcent(upper_ind[0]),single_open=upper_ind[1],
       compatible=int(valid(upper)),all_individual=int(valid(upper_ind)),at_control=verdict(ds,q,j),plus_epsilon=verdict(ds,above,j),
       survive=sum(t<upper for t in ctrl_thresh),
       **{'at'+str(int(100*d)):verdict(ds,d,j)for d in TOL}))
    profiles.append(dict(source=typ,dataset=s,group=k,gain=m,controls=len(ctrl),control_pct=pcent(q),control_open=p,median_pct=pcent(median([t[0]for t in ctrl_thresh]))))
  for src in sorted({sources(k)for k in data[s]}):
   for kind in ['null','paired','cross','joint']:
    ys=[rec['d']for k,t in data[s].items()if sources(k)==src for rec in t.values()if rec['type']==kind]
    for d in TOL:
     if ys:counts_table.append(dict(source=src,dataset=s,kind=kind,d=pcent(d),**counts(ys,d)))
 assert len(used)==len(alt)==len(errs)==200 and max(errs)<1e-10
 assert len(null)==96
 for name,vals in [('comparison',out),('controls',null),('summary',counts_table),('calibration',groups),('profile',profiles)]:write_csv(name+'.csv',vals)
 print('pairs',len(errs),'max_error',max(errs))
 dump('crosscheck.json',dict(n=len(errs),max_error=max(errs),controls=len(null)))
 for row in groups:
  if row['gain']=='bounded': print(row['group'],row['at21'],row['at_control'],row['survive'])
def corrected():
 v=raw()[0];diff={};scales={}
 for k,t in v.items():
  if k[0]not in 'XY'or not k.endswith('B'):continue
  k2=k[:-1]+'C';back=v[k2]
  arr=[]
  for (x,i,a),(x1,j,b) in zip(t,back):
   assert i==j and x==x1
   arr.append((x,i,(sum(map(F,a))-sum(map(F,b)))/3))
  diff[k]=arr
  if k.startswith(('X_400','Y_700')):scales[k[0],k[-3]]=arr[-1][-1]
 assert len(scales)==7 and min(scales.values())>0
 lines=[]
 for norm in (0,1):
  gr={}
  for tag,rows in diff.items():
   k,j,s=tag.rsplit('_',2)
   scale=scales[tag[0],j]if norm else O
   gr.setdefault(k,{})[j+s]=tocurve([[x,i,[str(y/scale)]]for x,i,y in rows])
  for k,g in gr.items():
   for key,kind,a,b in pairs(g):
    z=summary(reduce(single(a,b)))
    lines.append(dict(group=k,pair=key,normalized=norm,no_shift_pct=pcent(value(z[4][1])[0]),**{'at'+str(int(100*d)):verdict(z,d)for d in TOL}))
  print('difference',norm,Counter(x['at21']for x in lines if x['normalized']==norm))
 write_csv('difference.csv',lines)
if __name__=='__main__':
 assert __debug__;comparison();corrected()
