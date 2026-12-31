"""Recompute all comparisons using the supplied anonymized public summaries."""
from readouts import *
from itertools import product
def clean(x):
 if isinstance(x,F): return float(x)
 if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
 if isinstance(x,(tuple,list)):return [clean(v) for v in x]
 return x
def same_time(mode='hull'):
 p=panels(mode)
 def omit(d,key):return {i:v for i,v in d.items() if i!=key}
 a={g:test(d) for g,d in p.items()}
 for g,d in p.items():
  a[g]['leave_row']=[test(omit(d,i))['extra'] for i in d]
  a[g]['leave_stratum']=max(s['extra'] for i,s in a.items() if i!=g)
 count=sum(s['count'] for s in a.values())
 surv=[sum(s['surviving'][j] for s in a.values())for j in range(5)]
 return dict(strata=len(p),n=sum(map(len,p.values())),pairs=sum(len(d)*(len(d)-1)//2 for d in p.values()),
    strict=count,survive=surv,by_stratum=a)
def alternatives(d):
 # Disjoint sets are retained when one of two printed readings is chosen.
 spans=[]
 for choice in product(*d.values()):
  a,b=joint(choice)
  if a<=b:spans.append((a,b))
 out=[]
 for l,h in sorted(spans):
  if out and l<=out[-1][1]:out[-1]=(out[-1][0],max(h,out[-1][1]))
  else:out.append((l,h))
 return out
def perm(a,b):
 # Reassign chart rows to table rows, not endpoints.
 bounds={(i,j):div(a[i],b[j]) for i in a for j in b}
 lo=[];feasible=0;sign=[];monotone=0
 for js in permutations(b):
  pairs=list(zip(a,js))
  z=joint(bounds[ij] for ij in pairs)
  lo.append(z[0]/z[1])
  feasible+=z[0]<=z[1]
  sign.append(sum(a[i][0]>1>b[j][1] or b[j][0]>1>a[i][1] for i,j in pairs))
 return dict(feasible=feasible,best=max(F(1),min(lo)),opposite_range=[min(sign),max(sign)])
def contrast():
 x=cross(25)
 out={}
 for mode in ['first','last']:
  out[mode]={g:cx['Q'] for g,cx in cross(25,mode).items()}
 for g in 'AB':
  d=x[g]['Q']
  a,b=d['table'],d['chart']
  x[g]['separate_allowed']=alternatives({i:[out[m][g]['divide'][i]for m in ('first','last')] for i in a})
  x[g]['mapping']=perm(a,b)
  x[g]['extra']={}
  for p in (0,.1,.2,.5,1,2,3,4,5,10):
   s=1+F(str(p))/100
   h={i:widen(v,s**4)for i,v in a.items()}
   f={i:widen(v,s**2)for i,v in b.items()}
   x[g]['extra'][p]=dict(opposite=sum(h[i][0]>1>f[i][1] or f[i][0]>1>h[i][1] for i in a),
         table_above=sum(l>1 for l,u in h.values()),chart_below=sum(u<1 for l,u in f.values()),
         apart=sum(max(h[i][0],f[i][0])>min(h[i][1],f[i][1])for i in a),
         global_min=min(v[0] for v in h.values())/max(v[1]for v in f.values()),
         common=widen(d['common'],s**6))
  x[g]['extra_common']=float(d['max_over_min'])**(1/12)-1
  x[g]['can_rank']={end:test({i:(x[g][end]['table'][i],x[g][end]['chart'][i])for i in a})
                 for end in ('H','R','Q')}
  x[g]['opposite_limit']={i:max(0,min(float(a[i][0])**.25,float(b[i][1])**-.5)-1)for i in a}
  x[g]['apart_limit']={i:float(max(F(1),l,1/u))**(1/6)-1 for i,(l,u) in d['divide'].items()}
 result={}
 for pad in [0,10,25,40,50,70,75,100]:
  result[pad]={g:dict(common=q['Q']['common'],opposite=q['Q']['opposite'],R_lower=sum(v[1]<1 for v in q['R']['divide'].values()))for g,q in cross(pad).items()if g!='C'}
 # Test attainable witness in B at K=1.45
 B=x['B']['Q'];K=F('1.45')
 witness={}
 for i,v in B['table'].items():
  l,h=joint([v,mul(point(K),B['chart'][i])]);assert l<=h
  witness[i]=[(l+h)/2,(l+h)/2/K]
 # Post hoc checks. No latent biology is assumed.
 pooled={g+str(i):(v,x[g]['Q']['chart'][i]) for g in 'AB' for i,v in x[g]['Q']['table'].items()}
 limits={};extra={}
 for g in 'AB':
  q=x[g]['Q']
  limits[g]={'min_table_span':max(a for a,b in q['table'].values())/min(b for a,b in q['table'].values()),
             'max_graph_span':max(b for a,b in q['chart'].values())/min(a for a,b in q['chart'].values())}
  extra[g]={}
  for i in range(1,7):
   pick={r['time']:F(r['H'])/F(r['R'].split('|')[0])for r in rows('panels.csv')
     if r['table']=='5' and r['block']==g and int(r['row'])==i}
   t=pick['8']/pick['0']
   b=F('.60')+F('.08')*t if g=='A' else t/F('1.52')
   H,R=figures(25)[g][i]
   l,h=joint([R,div(H,point(b))])
   assert l<=h
   r=(l+h)/2
   extra[g][i]=dict(Q_table=t,Q_chart=b,R_chart=r,H_chart=r*b)
 # The pooled ordinal counterexample swaps A1/A6 in the graph only.
 altgraph=dict(A=['.780','.670','.660','.680','.690','.650'],B=['.770','.773','.767','.800','.776','.810'])
 permuted=[]
 more={}
 for g in 'AB':
  R=x[g]['R']
  more[g]=dict(R_max_table=max(v[1] for v in R['table'].values()),R_min_chart=min(v[0] for v in R['chart'].values()),
    R_below={p:sum(v[1]*F(100+p,100)**3<1 for v in R['divide'].values()) for p in [0,1,2,3,5,10]})
  for i,u in enumerate(altgraph[g],1):
   j={1:6,6:1}.get(i,i) if g=='A' else i
   lo,hi=x[g]['Q']['chart'][j]
   assert lo<=F(u)<=hi
   permuted.append((extra[g][i]['Q_table'],F(u)))
 ranked=sorted(permuted)
 assert all(b[1]>a[1] for a,b in zip(ranked,ranked[1:]))
 bcommon=joint(div(point(extra['B'][i]['Q_table']),v) for i,v in x['B']['Q']['chart'].items())
 return dict(main=x,printed_choices=out,pixel=result,witness_B=witness,span=limits,unpaired=more,
   pooled=test(pooled),swap_A16=ranked,examples=extra,first_exact_B=bcommon)
def repeats():
 by={};mismatches=[]
 for r in rows('repeat.csv'):
  j=int(r['day'])
  by.setdefault(j,{})[r['endpoint']]=(F(r['value']),(F(r['low']),F(r['high'])))
  v,l,h=map(hull,[r['value'],r['low'],r['high']])
  predicted=mul(div((h[0]-l[1],h[1]-l[0]),v),point(100))
  a,b=joint([predicted,hull(r['width'])])
  if a>b:mismatches.append([j,r['endpoint'],predicted])
 def one(idx):
  z={i:by[i]for i in idx}
  centers={i:d['H'][0]/d['R'][0] for i,d in z.items()}
  ci={i:div(d['H'][1],d['R'][1])for i,d in z.items()}
  alt=[]
  for seq in permutations(idx):
   q=[z[i]['H'][0]/z[j]['R'][0]for i,j in zip(idx,seq)]
   alt.append(max(q)/min(q))
  return dict(centers=centers,span=max(centers.values())/min(centers.values()),limits=ci,
    common=joint(ci.values()),max_possible=max(ci[i][1]/ci[j][0] for i,j in permutations(idx,2)),relabel=[min(alt),max(alt)])
 s={name:one(idx)for name,idx in [('U',range(1,4)),('V',range(4,9)),('V7',range(4,8))]}
 s['all_common']=joint([s['U']['common'],s['V']['common']])
 s['width_mismatch']=mismatches
 return s
def controls(w=1,ep=False,drop=False,pmround=False):
 p={}
 for r in rows('dual.csv'):
  m=int(r['month'])
  if m==0 or m==1 and drop:continue
  if r['table']=='22' and m==1 and ep:r['H']='2.132'
  def field(k):
   a,b=hull(r[k]);v=r.get('pm_'+k)
   z=0 if v is None else w*(hull(v)[1]if pmround else F(v))
   return a-z,b+z
  p.setdefault(m,{})[r['table']]=dict(D=mul(field('content'),mul(field('sec_pct'),point('0.01'))),H=field('H'),R=field('R'))
 x={}
 for m,d in p.items():
  e={k:div(d['21'][k],d['22'][k])for k in ('D','H','R')}
  t=joint([e['H'],e['R']]);e['K']=div(t,e['D']) if t[0]<=t[1] else None
  x[m]=e
 common=joint([v['K'] for v in x.values()]) if all(v['K'] for v in x.values())else None
 return dict(month=x,common=common)
def threshold():
 l,h=F(0),F(2)
 for _ in range(48):
  m=(l+h)/2
  q=controls(m)['common']
  if q and q[0]<=1<=q[1]:h=m
  else:l=m
 return [l,h]
def report():
 return clean(dict(same_time={mode:same_time(mode) for mode in ['hull','first','last']},
  contrast=contrast(),repeat=repeats(),control={key:controls(*args)for key,args in [
   ('base',[1]),('omit_pm',[0]),('twice',[2]),('EP',[1,True]),('drop1',[1,False,True]),('round_pm',[1,False,False,True])]},
  control_threshold=threshold()))
if __name__=='__main__':
 data=report()
 dest=root/'results.json'
 if '--save' in sys.argv:dest.write_text(json.dumps(data,indent=1,ensure_ascii=False)+'\n',encoding='utf8')
 assert data==json.loads(dest.read_text('utf8'))
 print('PASS all values reproduced')
