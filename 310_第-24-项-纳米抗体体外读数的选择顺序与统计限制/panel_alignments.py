"""Count unknown alignments by conditioning on one row, then grouping permutations by projections."""
from panels import *
from itertools import combinations
from math import prod
def classify(rows,drop):
 n=4-int(drop);mat=[[F(t) for t in r[2][:n]]for r in rows]
 scan=Scan([F(r[0])for r in rows])
 m=[sum(r)/n for r in mat]
 cut=interval(scan,m,m)[0]
 small=Scan([F(1)])
 signs=[];always=0;active=[];work=[]
 for k in range(n+1):
  flips=list(combinations(range(n),k))
  vals=[{c:(sum(r)-2*sum(r[j]for j in c))/n for c in flips}for r in mat]
  lo,hi=[[f(v.values()) for v in vals] for f in (min,max)]
  if interval(scan,lo,hi)[0]>=cut:
   always+=len(flips);continue
  if interval(scan,lo,hi,upper=True)[0]<cut:continue
  for q in scan.quads:
   small.quads=[q];ids=q[0]
   if interval(small,lo,hi,upper=True)[0]<cut:continue
   assert 3 in ids
   # Fix the fourth row by a common column renaming. Discard signs
   # whose own upper bounds are sub-threshold even for this contrast.
   for s in flips:
    a,b=lo[:],hi[:];a[3]=b[3]=vals[3][s]
    if interval(small,a,b,upper=True)[0]<cut:continue
    if s not in signs:signs.append(s)
    yes=set()
    for sel in product(*(flips if i!=3 else [s]for i in ids)):
     v=m[:]
     for i,c in zip(ids,sel):v[i]=vals[i][c]
     if interval(small,v,v)[0]>=cut:yes.add(sel)
    if yes:active.append((ids,s,yes))
 assert len(signs)==n-2
 P=list(permutations(range(n)))
 pools=[]
 for i in range(len(rows)):
  relevant={s for ids,s,_ in active if i in ids}
  proj=Counter(tuple(tuple(sorted(p[j]for j in s))if s in relevant else ()for s in signs)
               for p in (P[:1]if i==3 else P))
  pools.append(list(proj.items()))
 hist=Counter();cross=Counter()
 for tpl in product(*pools):
  col,weights=zip(*tpl);weight=prod(weights)
  seen={s for ids,s,yes in active if tuple(col[i][signs.index(s)]for i in ids)in yes}
  hist[always+len(seen)]+=weight
  cross[''.join(str(int(s in seen))for s in signs)]+=weight
 assert sum(hist.values())==factorial(n)**(len(rows)-1)
 return dict(conditional_row=rows[3][1],cut=cut,fixed=always,signs=signs,
  active=[dict(rows=[rows[i][1]for i in ids],flip=s,success=len(y))for ids,s,y in active],
  sizes=list(map(len,pools)),cross=dict(sorted(cross.items())),hist=dict(sorted(hist.items())))
if __name__=='__main__':
 data=json.loads(Path('source/extra.json').read_bytes());r=json.loads(Path('panels.json').read_bytes())
 out={key:classify(data['E1'],drop)for drop,key in enumerate(['E1','E1_drop_F'])}
 for k in ('E2','E3','E1_drop_F8_row'):
  t=r[k];a,b=t['guaranteed'];assert a==b
  out[k]={'hist':{a:factorial(t['n'])**(t['rows']-1)}}
 for k,v in out.items():
  t=r[k];assert t['count']in v['hist']
  print(k,v['hist'],v.get('cross'))
 dump('panel_alignments.json',out)
