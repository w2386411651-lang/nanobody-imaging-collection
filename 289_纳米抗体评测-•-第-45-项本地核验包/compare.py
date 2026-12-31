from common import *
def run():
 full=[];res=[];check=[];detail=[];imp=[];flow=[]
 for name,z in samples.items():
  b=defaultdict(list)
  for i,j in scope(z):
   key=('same' if source[i]==source[j]else 'cross') if doi(i)and doi(j) else 'unnamed'
   b[key+'_'+('same' if method[i]==method[j]else 'cross')].append((i,j))
   b['all'].append((i,j))
   if source[i]==source[j]and method[i]==method[j]:b['label'].append((i,j))
   if doi(i)and doi(j):
    b['bothdoi'].append((i,j))
    if source[i]==source[j]:b['doi'].append((i,j))
  for k,p in sorted(b.items()):
   r=means(p);t=totals(p)
   full.append([name,k,len(p),*t,*map(pp,r),pp(r[0]-r[2]),pp(r[1]-r[2]),pp(r[1]-r[0])])
  for k,v in table(z).items():
   flow.append([name,k,len(v),sum(i!=J[i]for i in v),sum(source[J[i]]!=k for i in v),sum(J[i]not in z for i in v)])
  for scopekey in ['same_same','doi','label','shared','unlisted']:
   p=b[scopekey] if scopekey in b else [(i,j)for i,j in b['same_same'] if (source[i]in inside)==(scopekey=='shared')]
   g=defaultdict(list)
   for i,j in p:g[source[i]].append((i,j))
   if not g:continue
   values={k:means(v)for k,v in g.items()}
   mac=tuple(map(avg,zip(*values.values())))
   mic=means(p)
   for weight,w in [('papers',mac),('pairs',mic)]:
    res.append([name,scopekey,weight,len(g),len(p),*map(pp,w),pp(w[0]-w[2]),pp(w[1]-w[2]),pp(w[1]-w[0])])
   for a,c,target in [(1,2,'keyed-bayes'),(0,2,'position-bayes'),(1,0,'keyed-position')]:
    d=[v[a]-v[c]for v in values.values()]
    leave=[avg(d[:j]+d[j+1:])for j in range(len(d))]if len(d)>1 else []
    check.append([name,scopekey,target,len(g),sum(t>0 for t in d),sum(t==0 for t in d),sum(t<0 for t in d),pp(avg(d)),pp(min(leave,default=None)),pp(max(leave,default=None)),str(sig(d))])
   if scopekey!='same_same':continue
   for k,p0 in g.items():
    v=values[k];q=table(z)[k]
    loo=avg([r[1]-r[2]for h,r in values.items()if h!=k])
    m=means([t for t in p if t not in p0])
    detail.append([name,k,int(k in inside),len(q),len(set(a for t in p0 for a in t)),len(p0),*totals(p0),*map(pp,v),pp(v[1]-v[2]),pp(v[0]-v[2]),pp(loo),pp(m[1]-m[2])])
   for i,j in p:imp.append([name,i,j,source[i],method[i],*V[i,j]])
 output('strata','set scope pairs pos2 key2 bay2 pos_pct key_pct bay_pct pos_minus_bay key_minus_bay key_minus_pos',full)
 output('summary','set scope weight groups pairs pos_pct key_pct bay_pct pos_minus_bay key_minus_bay key_minus_pos',res)
 output('robust','set scope contrast sources positive tied negative mean_pp omit_low omit_high flip_ref',check)
 output('papers','set doi shared rows rows_in_pairs pairs pos2 key2 bay2 pos_pct key_pct bay_pct key_minus_bay pos_minus_bay omit_macro omit_micro',detail)
 output('comparisons','set i j doi method pos2 key2 bay2',imp)
 output('flow','set source rows moved across_labels imported_from_omitted',flow)
 for v in res:
  if v[1]=='same_same':print(v)
 for v in check:
  if v[1]=='same_same'and v[2]=='keyed-bayes':print(v)
if __name__=='__main__':run()
