"""Recombine the preselected columns only. All temperatures and shifts in Celsius."""
from temperature import *
from collections import defaultdict
def vec(R,k):return arr([float(q[k])for q in R])
def diff(q):return float(q['kT'])-float(q['cT'])
def valid(q):return all(q[p+'ok']=='1' and q[p+'bound']=='0'for p in 'ck')
def evaluate(R):
 y=vec(R,'shift');out={}
 for k in ['zero','tangent','solo','second','ideal']:
  z=vec(R,k)if k!='zero'else y*0
  e=abs(y-z)
  out[k]=dict(mae=e.mean(),med=np.median(e),max=e.max(),same=int((z*y>0).sum()),improve=int((e<abs(y)).sum()))
 return dict(n=len(R),actual=summary(y),methods=out)
def run():
 r=rows('ratio.csv');s=rows('single.csv');direct=rows('direct.csv')
 assert len(r)==len(direct)==94 and len(s)==188
 assert all(q['id']==d['archive_index']and q['group']==d['cluster']for q,d in zip(r,direct))
 bad=[q['id']for q in r if not valid(q)]
 assert bad==[d['archive_index']for d in direct if d['c_ok']!='1'or d['k_ok']!='1']==['28','67']
 g=[q for q in r if valid(q)]
 u=[q for q in s if q['use']=='both'];assert len(u)==118 and all(valid(q)for q in u)
 P=defaultdict(list);traces=defaultdict(list)
 for q in g:P[q['group']].append(diff(q))
 for q in u:traces[q['id']].append(q)
 directerr=max(abs(diff(q)-float(v['delta']))for q,v in zip(r,direct)if valid(q))
 print('independent',directerr)
 y=both(list(P.values()))
 y['attempts']=94;y['bad']=bad;y['direct_diff']=directerr
 y['max_recovered']=max(abs(vec(g,'Tfile')-vec(g,'cT')))
 y['multistart_change']=max(abs(vec(g,'best_shift')-vec(g,'shift')))
 y['multi_lt5']=sum(q['cconcur']!='5'or q['kconcur']!='5' for q in g)
 y['checks']={k:[min(vec(r,k)),max(vec(r,k))]for k in 'grid_C grid_K grid_Kequal relative_RSS abs_R2'.split()}
 J=defaultdict(list);w=[];L=load();keys=rows('source/keycheck.csv')
 for n,q in enumerate(keys,1):
  assert int(q['row'])==n
  if q['matches']=='1':assert abs(float(q['tm'])-float(L[n-1]['avg']))<=.005001
 for q in r:
  if q['use']not in ('ratio','both'):continue
  parts=traces[q['id']]if q['use']=='both' else [q]
  assert all(valid(a)for a in parts)and len(parts)==(2 if q['use']=='both' else 1)
  t=arr([[float(a[k])for k in ['Tfile','cT','kT']]for a in parts])
  J[int(q['row'])].append((q['use'],t.mean(0)))
  w.append([q['row'],q['id'],q['use'],*t.mean(0),np.mean(t[:,2]-t[:,1])])
 write('run_labels','row id use file_T refit_C refit_K shift',w)
 complete=[];by=defaultdict(list);tab=[]
 for n,l in sorted(J.items()):
  a=arr([v for _,v in l]);f,c,k=a.mean(0);t=float(L[n-1]['avg'])
  m=l[0][0];b=keys[n-1]
  assert abs(t-f)<1e-5
  if len(l)==2:
   by[m].append(a[:,2]-a[:,1]);complete.append(k-c)
  tab.append([n,m,len(l),t,f,c,k,k-c,k-t,abs(c-t),b['bench_row'],b['tm'],sd(a[:,1])if len(l)==2 else '',sd(a[:,2])if len(l)==2 else ''])
 write('labels','row source runs file_mean archive_mean refit_C refit_K shift delta_from_file abs_C_vs_file benchmark_row benchmark_tm sd_C sd_K',tab)
 labels={k:both(v)for k,v in by.items()}
 labels['total']=summary(complete)
 labels['matched']=sum(bool(t[10])for t in tab if t[2]==2)
 labels['max_original_delta']=max(t[9]for t in tab)
 labels['partial']=[t for t in tab if t[2]==1]
 labels['reversed']={}
 for mode in ['all','both']:
  A=[v for v in tab if v[2]==2 and (mode=='all'or v[1]==mode)]
  rev=[min(abs(a[5]-b[5]),abs(a[6]-b[6]))for i,a in enumerate(A)for b in A[:i]if (a[5]-b[5])*(a[6]-b[6])<0]
  labels['reversed'][mode]=dict(n=len(A),nt=len(rev),gap=max(rev,default=0))
 labels['channel_repeat']={}
 for f in ['cT','kT']:
  B=defaultdict(list)
  for v in traces.values():
   a,b=sorted(v,key=lambda q:q['channel']);B[a['row']].append(float(b[f])-float(a[f]))
  x,y1=arr([a for a in B.values()if len(a)==2]).T
  labels['channel_repeat'][f]=dict(n=len(x),r=cor(x,y1),same=int((x*y1>0).sum()))
 ext=rows('external_results.csv');inner=rows('internal_predictions.csv')
 observations={}
 for subset in ['single','complex','control']:
  for window in ['full','local','trim']:
   A=[q for q in ext if q['type']==subset and q['window']==window]
   if not A:continue
   B=[q for q in A if q['eligible']=='1']
   V=evaluate(B);V['excluded']=len(A)-len(B);V['multi']=max(abs(vec(B,'best_shift')-vec(B,'shift')))
   pairs=[]
   for a,b in zip(A[::2],A[1::2]):
    assert a['unit']==b['unit']
    if a in B and b in B:
     pairs.append({k:(float(a[k])+float(b[k]))/2 for k in ['shift','tangent','solo','second','ideal']})
   if pairs:V['pairs']=evaluate(pairs)
   if subset=='single'and window=='full':
    V['omit_A1']=evaluate([a for a in B if a['unit']!='A1'])
   observations[subset+'_'+window]=V
 for kind in ['single','ratio']:
  observations[kind+'_study']=evaluate([v for v in inner if v['type']==kind and v['eligible']=='1'and (kind=='ratio'or v['use']=='both')])
 mode={}
 for k,A in [('all',s),('adopted',u)]:
  v=mode[k]=dict(n=len(A),regular=sum(valid(q)for q in A),grid_C=max(vec(A,'grid_C')),grid_Kmin=min(vec(A,'grid_K')))
  for l in ['raw_dt','smoothcut_dt','cutsmooth_dt']:
   B=abs(vec(A,l));v[l]=[int((B<.01).sum()),int((B<.001).sum()),np.median(B),max(B)]
 mode['adopted']['sensitivity']=summary(vec(u,'shift'))
 mode['adopted']['alternative']=max(abs(vec(u,'best_shift')-vec(u,'shift')))
 fr=rows('freedom.csv')
 free={k:dict(negative=int((vec(fr,k)<0).sum()),median=np.median(vec(fr,k)),span=[min(vec(fr,k)),max(vec(fr,k))])for k in list(fr[0])[3:]}
 dump('summary',dict(ratio=y,single=mode,labels=labels,transfer=observations,freedom=free))
 print('ratio',y)
 print('labels',labels)
if __name__=='__main__':run()
