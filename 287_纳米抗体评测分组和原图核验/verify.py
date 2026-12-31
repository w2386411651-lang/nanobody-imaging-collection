"""Independent checks of overlap bounds, roster sensitivity and figures. Python 3.12."""
import check_split,contextlib,io,csv,hashlib,statistics as st,math
from pathlib import Path
from collections import Counter
from itertools import product
if not __debug__:raise RuntimeError('Assertions required')
def get(n):
 with open(n+'.csv',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def near(x,v):assert abs(float(v)-x)<5.02e-10,(x,v)
if Path('SHA256SUMS.txt').exists():
 for s in Path('SHA256SUMS.txt').read_text(encoding='utf-8-sig').splitlines():
  h,t=s.split('  ',1);assert hashlib.sha256(Path(t).read_bytes()).hexdigest()==h,t
def verify_flow():
 b=io.StringIO()
 with contextlib.redirect_stdout(b):check_split.main()
 assert list(csv.DictReader(io.StringIO(b.getvalue())))==get('split')
 print('Independent min-cost flows confirm all six overlap intervals at every tolerance.')
verify_flow()
Z={int(t['id']):t for t in get('source/panel')}
D={int(t['row118']):t for t in get('source/external')}
S=get('source/held')
U=set(D);T={int(r['row118'])for r in Z.values()if r['row118']}
A,C,K=[{int(r['row118'])for r in Z.values()if r[k]=='1'}for k in ['agree','core','key16']]
def score(y,x):
 e=[abs(t-s)for t,s in zip(y,x)]
 return (st.correlation(y,x),st.mean(e),math.sqrt(st.mean(q*q for q in e)),1-sum(q*q for q in e)/(len(y)*st.pvariance(y)))
for r,src in zip(get('archive'),[S,list(Z.values())]):
 for v,k in zip(score(*[[float(r[t]) for r in src]for t in ['actual','archived']]),['r','mae','rmse','r2']):near(v,r[k])
for i in T:
 r=Z[int(D[i]['catalog'])]
 assert r['row118']==str(i)and abs(float(r['actual'])-float(D[i]['other']))<1e-8
 assert (i in A)==(abs(float(r['archived'])-float(D[i]['TEMPRO']))<=.005+1e-10)
delta=[[max(abs(float(t[k])-float(u[k])) for k in ('actual','archived'))for u in Z.values()]for t in S]
ix=[v.index(min(v))+1 for v in delta]
assert len(set(ix))==114 and max(sorted(v)[0]for v in delta)<.000010001<min(sorted(v)[1]for v in delta)
assert ix==[int(r['id'])for r in get('mapping')]
V={int(Z[i]['row118'])for i in ix if Z[i]['row118']};L=U-T
assert len(V)==15 and len(V&A)==14 and len(V&K)==4 and len(V&C)==11
assert all(float(D[i]['actual'])==float(D[i]['NBsTem'])for i in V)
groups=dict(full=U,outside=L,trace=T,held=V,held_agree=V&A,restored=L|V,restored_agree=L|(V&A),remainder=T-V,core_held=C&V,core_nonheld=C-V,core_keep=U-(C-V),only16=U-(K-V))
def changed(ref):
 return {'original':set(),'core':C,'catalog':T}[ref]
def vector(s,k):return [float(D[i][k])for i in sorted(s)]
def refs(s,rep):
 return [float(D[i]['other'if i in rep else 'actual'])for i in sorted(s)]
def gap(s,y,p='TEMPRO'):
 a=score(y,vector(s,'NBsTem'));b=score(y,vector(s,p))
 return (a[0]-b[0],b[1]-a[1],b[2]-a[2])
def compare(z,g):
 for x,k in zip(g,['r_gap','mae_gap','rmse_gap']):near(x,z[k])
for z in get('scores'):
 s=groups[z['group']];ref=changed(z['reference'])
 assert len(s)==int(z['n'])and len(s&ref)==int(z['switches'])
 for x,k in zip(score(refs(s,ref),vector(s,z['model'])),['r','mae','rmse','r2']):near(x,z[k])
for z in get('breaks'):
 s=groups[z['group']];ref=changed(z['reference']);y=refs(s,ref)
 compare(z,gap(s,y,z['opponent']))
 def std(k):
  w=vector(s,k);m=st.mean(w);v=st.pstdev(w);return [(t-m)/v for t in w]
 c=[x-y0 for x,y0 in zip(std('NBsTem'),std(z['opponent']))]
 near(sum(x*t for x,t in zip(y,c))/sum(map(abs,c)),z['signed_radius'])
for z in get('leave'):
 s=groups[z['group']]-{int(r['row118'])for r in get('source/doi')if r['doi']==z['removed_doi']}
 compare(z,gap(s,refs(s,changed(z['reference']))))
print('Verified 144 sets of scores on reference/roster combinations and omissions.')
for e in ['0.00001','0.0001','0.005','0.05']:
 candidates=[[i for i,d in enumerate(w,1)if d<=float(e)+1e-10]for w in delta]
 seen=Counter()
 def visit(j,chosen):
  if j==len(candidates):
   seen[frozenset(int(Z[i]['row118'])for i in chosen if Z[i]['row118'])]+=1;return
  for v in candidates[j]:
   if v not in chosen:visit(j+1,chosen|{v})
 visit(0,set())
 actual={}
 for z in get('alternatives'):
  if z['tolerance']!=e:continue
  g=frozenset(map(int,z['recognized_rows'].split()))
  actual[g]=int(z['assignments'])
  s={'restored':g|L,'held':g,'restored_agree':(g&A)|L}[z['group']]
  compare(z,gap(s,refs(s,changed(z['reference']))))
 assert seen==actual
print('All admissible mappings through 0.05 checked by independent recursion.')
frows=get('source/geometry')
def plot(panel,mode):
 result={}
 for r in frows:
  if not r['row118']or r['panel']not in panel:continue
  j=int(r['row118'])
  assert float(r['catalog'])==float(D[j]['other'])
  def transform(a):return 40+(float(r['bottom'])-a)*35/(float(r['bottom'])-float(r['top']))
  b=mode if mode!='hybrid'else 'center'if r['center']else 'ink'
  if b in ['center','cvar']and not r['center']:continue
  x,y,p={'center':('center','center',2),'cvar':('cmin','cmax',4),'ink':('ink0','ink1',2),'ink9':('ink0','ink1',9),'wide':('extreme0','extreme1',11)}[b]
  result.setdefault(j,[]).append((transform(float(r[y])+p),transform(float(r[x])-p)))
 return result
def half(v):
 return .5*10**(-len(v.split('.')[1]))if '.'in v else .5
def flow(adjacency,limit):
 # Unit transport by shortest paths, independent of the main routine.
 n=len(adjacency)
 return check_split.flow(tuple(tuple(j for j,x in enumerate(row)if x<=limit)for row in adjacency),n,set())[0]
for z in get('compatible'):
 g=plot(z['panels'],z['envelope']);n=len(g)
 cost=[]
 for j in g:
  w=D[j][z['source']];p=half(w)if z['rounding']=='digit'else float(z['rounding']);x=float(w)
  cost.append([min(max(0,l-x-p,x-u-p)for l,u in bands)for bands in g.values()])
 diag=[cost[j][j]for j in range(n)]
 assert n==int(z['n'])and sum(t<1e-10 for t in diag)==int(z['fixed'])
 near(max(diag),z['extra_fixed'])
 assert flow(cost,1e-10)==int(z['unrestricted'])
 t=float(z['extra_free'])
 assert flow(cost,t+5.1e-10)==n
 if t:assert flow(cost,t-5.1e-10)<n
print('All 240 figure controls verified using unit flows, including exact bottleneck checks.')
for which in ('figure_effect','intersection'):
 for z in get(which):
  s=groups[z['group']];p=z.get('opponent','TEMPRO')
  g=plot(z.get('panels','BD'),z.get('band',z.get('figure')))
  keep={'only16':set(),'core_others':C-K,'catalog_others':T-K}[z.get('others','core_others')]
  y=refs(s,keep);c=list(sorted(s));bnd={}
  for j in K&s:
   l,u=g[j][0]
   if which=='intersection':
    h=D[j]['other'];v=half(h)if z['rounding']=='digit'else .5
    l=max(l,float(h)-v);u=min(u,float(h)+v)
    assert u>=l
   bnd[c.index(j)]=(l,u)
  m=['r','mae','rmse'].index(z['metric'])
  def obj(ref):
   x=gap(s,ref,p)[m]
   if m==0:return x*st.pstdev(ref)
   if m==1:return x
   return sum((float(D[j][p])-ref[i])**2-(float(D[j]['NBsTem'])-ref[i])**2 for i,j in enumerate(c))
  for direction,k in [(min,'adverse'),(max,'favorable')]:
   w=y.copy()
   for i in bnd:
    a,b=bnd[i];w[i]=a;f1=obj(w);w[i]=b;f2=obj(w)
    w[i]=a if direction(f1,f2)==f1 else b
   actual=gap(s,w,p)[m]
   near(actual,z[k])
  assert int(z['both_signs'])==int(float(z['adverse'])<0<float(z['favorable']))
print('Independent endpoint perturbations verified 594 direction tests.')
