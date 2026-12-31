"""Independent check. No imports from the research code, no numerical packages."""
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
import csv,hashlib
if not __debug__:raise RuntimeError("Enable assertions")
def rd(name):
 with open(name+'.csv',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def numbered(name,n=640):
 d=rd(name)
 assert sorted(int(r['row'])for r in d)==list(range(1,n+1))
 return {int(r['row']):r for r in d}
if Path('SHA256SUMS.txt').exists():
 for l in Path('SHA256SUMS.txt').read_text(encoding='utf-8-sig').splitlines():
  h,p=l.split('  ',1);assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h,p
U=range(1,641);data=numbered('source/records');S=numbered('source/strata')
assert len(data)==640
M=numbered('map');doi0=defaultdict(set);cat=defaultdict(set);ids=defaultdict(list)
for r in rd('source/papers')+rd('source/multiple'):doi0[int(r['row'])].add(r['doi'])
for r in rd('source/catalog'):
 i=int(r['row']);cat[i].add(r['doi']);ids[i].append(r['accession'])
assert len(doi0)==405 and all(cat[i]==v for i,v in doi0.items())
assert all(r['method']==data[int(r['row'])]['method']and int(r['n_ids'])==len(ids[int(r['row'])])for r in rd('source/papers'))
assert {i for i in doi0 if len(doi0[i])==2}=={228,447}
assert {int(r['i'])*1000+int(r['j']) for r in rd('source/equal')}=={i*1000+j for i,j in combinations(sorted(doi0),2) if len(doi0[i])==1 and doi0[i]==doi0[j] and data[i]['method']==data[j]['method']and data[i]['equal_key']==data[j]['equal_key']}
R='10.1080/19420862.2024.2442750';K='10.1038/s41598-018-26338-z';P='10.1038/s41467-023-37668-6';O='Ortega-unpublished'
study=doi0.copy();labels=doi0.copy()
for l,h,key,p in [(1,95,'stAbPred_GenScript',R),(96,159,'stAbPred_patrick',K),(160,193,'stAbPred',R),(599,617,'aubincollab',O),(618,640,'pietro',P)]:
 for i in range(l,h+1):
  assert data[i]['label']==key and data[i]['method']=='nanoDSF'
  study[i]={p};labels[i]={key}
assert {i for i in U if K in study[i]}==set(range(96,160))|{225}
assert [i for i in range(96,160)if not cat[i]]==[155]
assert all(cat[i]=={K}for i in range(96,160)if i!=155)
assert len({v for i in ids for v in ids[i]})==494
assert sum(len(ids[i])for i in U if i not in doi0)==74
assert sum(bool(ids[i])for i in U if i not in doi0)==71
for i in U:
 assert M[i]['measured']=='|'.join(sorted(study[i]))and M[i]['label']==data[i]['label']
 assert M[i]['historical']==('' if i in doi0 else '|'.join(sorted(cat[i])))
def flip(d):
 a=defaultdict(set)
 for i,v in d.items():
  for k in v:a[k].add(i)
 return a
def cols(name,fields):
 a=numbered(name);return [{i:int(a[i][f])for i in U}for f in fields]
old=cols('source/strata','abc')
def profile(f):
 assert set(f.values())=={0,1,2}
 return Counter((int(S[i]['stratum']),f[i])for i in U)
q=profile(old[0]);assert all(profile(f)==q for f in old)
def singles(d,k,v):
 return [i for i in sorted(v) if d[i]=={k}]
def pairs(w):
 return [(i,j)for i,j in combinations(w,2)if data[i]['method']==data[j]['method']and data[i]['equal_key']!=data[j]['equal_key']]
def sets(v,rounds):
 return [{i:len(v)-sum(f[i]==f[h]for h in v)for i in v}for f in rounds]
def rounds_for(i,j,x,y):
 return [n[i]for n,f in zip(y,x)if i==j or f[i]==f[j]]
doc={i:v for i,v in study.items()if O not in v}
ref={(r['mode'],r['kind'],r['source']):r for r in rd('by_source')}
for mode,d in [('base',doi0),('labels',labels),('doi',doc),('study',study)]:
 for k,v in flip(d).items():
  w=singles(d,k,v);Y=sets(v,old)
  for kind,b in [('row',[(i,i)for i in w]),('pair',pairs(w))]:
   t=ref.pop((mode,kind,k));aa=[rounds_for(i,j,old,Y)for i,j in b]
   assert list(map(int,list(t.values())[3:]))==[len(v),len(w),len(b),sum(bool(a)for a in aa),sum(len(a)>1 for a in aa),sum(0 in a for a in aa),sum(0 in a and max(a)>0 for a in aa),min(n[i]for n in Y for i in w)]
assert not ref
for r in rd('optimum'):
 m=r['mode']
 u={i:set((labels if m=='labels'else study)[i])for i in U}
 for i in U:
  if m in ['history','both']:u[i]|=cat[i]
  if m in ['common','both']and i<194:u[i].add('shared')
 z=flip(u)
 a={i:i for i in U}
 while True:
  b={i:min(a[j]for k in u[i]for j in z[k])for i in U}
  if a==b:break
  a=b
 d=numbered('split_'+m)
 assert all(int(d[i]['component'])==a[i]==int(M[i][m]) for i in U)
 f=cols('split_'+m,['fold'])[0]
 assert all(len({f[i]for i in v})==1 for v in z.values())
 assert len(set(a.values()))==int(r['groups'])
 mx=max(Counter(a.values()).values());assert mx==int(r['largest'])
 size=[list(f.values()).count(j)for j in range(3)]
 assert size[0]==max(mx,214)and 0<=size[1]-size[2]<=1
 assert size==[int(r['cap'+str(j)])for j in range(3)]
 h=profile(f)
 assert sum((q-h).values())==sum((h-q).values())==int(r['achieved'])==int(r['lower'])
fixed=cols('fixed',['fold'])
more=cols('positive2',['s1','s2'])
fresh=cols('positive3',['s1','s2','s3'])
for f in fixed+more+fresh:assert profile(f)==q
ceilings={r['source']:r for r in rd('ceiling')}
ans=Counter();direct={};votes=Counter()
for k,v in flip(study).items():
 b=pairs(singles(study,k,v));ans['pairs']+=len(b)
 masks=[sum((Counter(int(S[i]['stratum'])for i in v)-Counter({g:c for (g,e),c in q.items()if e==j})).values())for j in range(3)]
 can=min(masks)==0
 t=ceilings[k]
 assert list(map(int,list(t.values())[1:]))==[min(v),len(v),len(b),*masks,min(masks),len(b)*can,len(b)*(can and len(v)>2)]
 for name,x in [('old',old),('fixed',fixed),('plus',old+fixed+more),('new',fixed+fresh)]:
  y=sets(v,x)
  for i,j in b:
   n=rounds_for(i,j,x,y);zero=0 in n;dual=zero and max(n)>0
   if name=='old':
    if dual:direct[i,j]=k
    if n:votes[k]+=1
   if name!='old':assert zero==can
   if name in ('plus','new'):assert dual==(can and len(v)>2)
   ans[name+'_zero']+=zero;ans[name+'_dual']+=dual
assert set(direct)=={(381,383),(382,383)} and len(set(direct.values()))==1
assert sum(votes.values())==9111
assert ans['pairs']==13169 and ans['old_zero']==9 and ans['fixed_zero']==988 and ans['new_dual']==ans['plus_dual']==983
v=flip(study)['10.1016/j.pep.2021.105906'];assert v=={390,391,392}and len(pairs(sorted(v)))==3
assert all(f[390]==f[391]!=f[392]for f in old)
ext=numbered('source/external',83)
for field,target in [('source',(25,45,13)),('plot',(22,48,13))]:
 r=Counter(v[field]for v in ext.values());known=set(flip(doc))
 assert (sum(n for k,n in r.items()if k in known),sum(n for k,n in r.items()if k.startswith('10.')and k not in known),sum(n for k,n in r.items()if not k.startswith('10.')))==target
print('Independent checks passed.',dict(ans))
# Optional capacity permutation. Costs are measured against the fixed historical columns.
alt=cols('alternate',['fold'])[0]
assert Counter(alt.values())=={0:213,1:214,2:213}
assert all(len({alt[i]for i in v})==1 for v in flip(study).values())
assert sum((profile(alt)-q).values())==158
assert min((sum(int(r[k])for k in 'ABCD')-214+4)//5 for r in rd('bounds')if r['mode']=='study')==158
print('Capacity permutation verified.')
