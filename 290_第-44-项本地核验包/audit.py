"""Recount all eligible records and pairs, keeping publication and label scenarios separate."""
from groups import *
def support(m):
 b=bins(m);results=[];ex=[];details=[]
 for group,v in sorted(b.items()):
  w=[i for i in sorted(v)if len(roots(m,i))==1]
  train={(i,t):sum(F[j][t]!=F[i][t]for j in v)for i in w for t in T}
  row=[(i,0) for i in w]
  pairs=[(i,j)for i,j in combinations(w,2) if rec[i]['method']==rec[j]['method']and rec[i]['equal_key']!=rec[j]['equal_key']]
  for kind,items in [('row',row),('pair',pairs)]:
   cnt=Counter()
   for i,j in items:
    a=[train[i,t]for t in T if not j or F[i][t]==F[j][t]]
    key=(len(a),int(0 in a),int(0 in a and max(a)>0))
    cnt[key]+=1
    if key[-1]:ex.append((m,group,kind,i,j or '',*[(train[i,t]if not j or F[i][t]==F[j][t]else '')for t in T]))
   results.append((m,kind,group,len(v),len(w),len(items),*[sum(c for k,c in cnt.items()if k[0]>=n)for n in [1,2]],*[sum(c*k[n]for k,c in cnt.items())for n in [1,2]],min(train.values(),default='')))
 return results,ex
if __name__=='__main__':
 cols='mode kind source all_rows single eligible joint repeat any_zero direct min_train'
 a=[];b=[];c=[]
 for m in ['base','labels','doi','study']:
  u,v=support(m);a+=u;b+=v
  for k in ['row','pair']:
   z=[e for e in u if e[1]==k]
   c.append([m,k,len(z),sum(x[5]>0 for x in z),*[sum(x[i] for x in z)for i in range(5,10)],sum(x[9]>0 for x in z)])
   print(c[-1])
 save('by_source',cols,a);save('direct','mode source kind i j a b c',b)
 save('support','mode kind sources eligible_sources eligible joint repeat any_zero direct direct_sources',c)
 code={m:{i:k for k,v in components(m).items()for i in v}for m in modes}
 save('map','row label measured historical '+ ' '.join(modes),[(i,label(i),'|'.join(sorted(roots('study',i))),'|'.join(sorted(archive[i])) if not orig(i) else '',*[code[m][i]for m in modes])for i in U])
 ext=read('source/external');d=[]
 for k in ['source','plot']:
  x=Counter(r[k]for r in ext)
  for p,n in x.items():
   d.append((k,p,n,'shared'if p in bins('study')else 'unlisted'if p.startswith('10.')else 'unknown'))
  print(k,Counter(y[3]for y in d if y[0]==k),Counter([y[3]for y in d if y[0]==k for _ in range(y[2])]))
 save('external_check','field source n state',d)
