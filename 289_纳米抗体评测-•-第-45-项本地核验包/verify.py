"""Independent checks of samples, rankings, reversal lists and joint thresholds."""
import csv,hashlib
from fractions import Fraction as F
from math import lcm
from pathlib import Path
from itertools import combinations
from collections import defaultdict,Counter
from functools import lru_cache
if not __debug__:raise RuntimeError("Enable assertions")
if Path('SHA256SUMS.txt').exists():
 for row in Path('SHA256SUMS.txt').read_text(encoding='utf-8-sig').splitlines():
  h,p=row.split('  ',1);assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h,p
def get(p):
 with open(p+'.csv',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def rows(s):return {int(r)for r in s.split()}
D={int(v['row']):v for v in get('source/ranks')}
J={int(v['ordinal_in_comparison']):v for v in get('source/ordinals')}
all83=set(D);mid=all83-{3,4,5,13,14,15,22};strict=mid-({45}|set(range(70,81)))
assert all83==set(range(1,84))==set(J)
assert all(x['source']==D[int(x['row'])]['source']for x in get('source/external'))
for i,x in D.items():
 j=int(J[i]['ordinal_in_export_with_this_ID'])
 assert j==(i if i<=41 else i+1 if i<83 else 42)
 assert x['keyed']==D[j]['position']
assert strict=={i for i,r in J.items() if r['kept_in_compatible_76']==r['name_literal']==r['input_field_literal']=='1'}
sets={'all83':all83,'recon76':mid,'strict64':strict,'omit2':strict-{44,69},'omit_prior':strict-{46,81},'omit4':strict-{44,46,69,81}}
def edges(z):
 groups=defaultdict(list)
 for i,j in combinations(sorted(z),2):
  a,b=D[i],D[j]
  if a['source']!=b['source']or not a['source'].startswith('10.')or a['method']!=b['method']or a['y']==b['y']:continue
  if int(a['y'])>int(b['y']):a,b=b,a
  def one(k):return 1 if a[k]==b[k]else 2*int(int(a[k])<int(b[k]))
  groups[a['source']].append((i,j,one('position'),one('keyed'),one('bayes')))
 return groups
def scores(g):
 return [F(sum(x[c]for x in g),len(g)*2) for c in [2,3,4]]
def report(groups,weight):
 a=[scores(x)for x in groups.values()]if weight=='papers'else [scores(sum(groups.values(),[]))]
 return [sum(w)/len(a)for w in zip(*a)]
def diff(groups,weight,key=1):
 s=report(groups,weight);return s[key]-s[2]
def ok(v,t):assert abs(100*v-F(t))<F(1,10**7)
for r in get('summary'):
 if r['scope']!='same_same':continue
 g=edges(sets[r['set']])
 assert int(r['groups'])==len(g)and int(r['pairs'])==sum(map(len,g.values()))
 for n,v in zip(['pos_pct','key_pct','bay_pct'],report(g,r['weight'])):ok(v,r[n])
for r in get('papers'):
 g=edges(sets[r['set']]);v=g.pop(r['doi'])
 assert scores(v)==[F(int(r[k]),2*len(v))for k in ['pos2','key2','bay2']]
 ok(diff(g,'papers'),r['omit_macro']);ok(diff(g,'pairs'),r['omit_micro'])
seen=set()
for r in get('reversals'):
 drop=frozenset(rows(r['dropped']));assert len(drop)==7 and drop<=strict and drop not in seen
 seen.add(drop);g=edges(strict-drop)
 assert set(edges(strict))-set(g)=={'10.1021/acsomega.9b00730'}
 assert len(drop&{26,27})==1
 for k,w in [('paper_exact','papers'),('pair_exact','pairs')]:
  assert diff(g,w)==F(r[k])<0
assert len(seen)==144==int(get('strict_joint')[-1]['neg_neg'])
for r in get('endpoints'):
 t=rows(r['dropped']);assert len(t)==83-int(r['keep'])
 if r['scope']=='locked':assert Counter(D[i]['source']for i in all83-t)==Counter(D[i]['source']for i in mid)
 a,b,c=report(edges(all83-t),r['weight'])
 assert {'key_minus_bay':b-c,'pos_minus_bay':a-c,'key_minus_pos':b-a}[r['contrast']]==F(r['exact_fraction'])
print('All primary means, omission checks, endpoint witnesses and 144 distinct simultaneous reversals verified.')
# Independent feasibility test: retain the least paper sum by deletion count
# and signed number of correct pairs; no denominators of pooled scores required for signs.
def cases(g):
 ids=sorted(set(a for e in g for a in e[:2]));h=len(ids)
 codes={i:1<<j for j,i in enumerate(ids)}
 links=[(codes[e[0]]+codes[e[1]],e[3]-e[4])for e in g]
 prof=defaultdict(set)
 for mask in range(1<<h):
  if mask.bit_count()==0:continue
  n=tot=0
  for pair,val in links:
   if pair&mask==pair:n+=1;tot+=val
  prof[h-mask.bit_count()].add((n,tot))
 prof[h].add((0,0))
 return [(d,n,b)for d,s in prof.items()for n,b in s]
def threshold(z,require,prof,target):
 # Rows not participating in any pair can only waste deletions. Search <= budget.
 L=lcm(*(n for c in prof for d,n,b in c if n));best={(0,0):0}
 for candidates in prof:
  nextmap={}
  for d,n,b in candidates:
   if not n and require:continue
   delta=L*b//n if n else 0
   for (i,v),p in best.items():
    if i+d>target:continue
    k=(i+d,v+b)
    if k not in nextmap or nextmap[k]>p+delta:nextmap[k]=p+delta
  best=nextmap
 first=min(i for (i,v),p in best.items()if p<0 and v<0)
 weak=min(i for (i,v),p in best.items()if p<=0 and v<=0)
 assert first==target,(len(z),require,first)
 print('Rows / require all papers / first both nonpositive / first both negative:',len(z),require,weak,first)
for z,n,j in [(strict,7,10),(all83,9,17)]:
 prof=[cases(g)for g in edges(z).values()]
 for required,target in [(False,n),(True,j)]:
  threshold(z,required,prof,target)
  pref=('retain'+str(len(z))+'_')if required else 'strict_'if n==7 else ''
  p=defaultdict(list)
  for r in get(pref+'frontier'):
   t=rows(r['dropped']);g=edges(z-t)
   assert t<=z and len(z)-len(t)==int(r['keep'])
   if required:assert set(g)==set(edges(z))
   pair=(diff(g,'papers'),diff(g,'pairs'))
   assert (F(r['papers']),F(r['pairs']))==pair
   p[r['keep']].append(pair)
  for r in get(pref+'minimax'):
   a=p[r['keep']];v=min(max(x,y)for x,y in a)
   assert v==F(r['max_exact'])
   if len(z)-int(r['keep'])==target:assert v<0
  for r in get(pref+'mixture'):
   a=p[r['keep']];opt=F(r['best_lambda'])
   def test(w):return min(x*w+y*(1-w)for x,y in a)
   assert test(F(1,2))==F(r['half_exact']) and test(opt)==F(r['best_exact'])
   slopes=[x-y for x,y in a if x*opt+y*(1-opt)==test(opt)]
   assert (opt==1 or min(slopes)<=0)and(opt==0 or max(slopes)>=0)
   if r['low_boundary']:
    for k,t in [('low_boundary','zero_ok'),('high_boundary','one_ok')]:
     u=F(r[k])
     assert test(u)==0 or (u in (0,1) and test(u)>0 and int(r[t])==1)
   else:assert test(opt)<=0
print('Checked joint sign thresholds independently and all displayed frontier points as witnesses.')
