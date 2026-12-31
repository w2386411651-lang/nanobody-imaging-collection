"""External verification of witnesses, cell decomposition, independent LP comparison."""
from extract import *
from collections import Counter
from itertools import combinations
def get(key):return json.loads(Path(key+'.json').read_bytes())
S=get('panels')['series'];R=get('results');G=get('independent')
def raw(code,mode,i):
 p=S[code];o=[]
 for v,k,d in p['points']:
  x=F(v)
  if mode=='nozero' and not x:continue
  y=list(map(F,d.values()))
  if mode=='mean':y=[sum(y)/len(y)]
  if len(mode)==2:
   if mode[i]not in d:continue
   y=[F(d[mode[i]])]
  o.append((x,min(y),max(y),sum(y)/len(y)))
 return o
def crosscheck():
 assert len(R)==217
 n=0;cells=0
 for k,z in R.items():
  A,B=[raw(z[c],z['mode'],i)for i,c in enumerate('ab')]
  low,top=[next(x for x,*_ in row if x)for row in [A,B]]
  lo=2*top/A[-1][0];hi=B[-1][0]/(2*low)
  part=sorted({lo,hi,F(1)}|{q/x for x,*_ in A if x for q,*_ in B if lo<=q/x<=hi})
  rlist=list(map(F,z['rs']))
  assert part==rlist[::2]and len(rlist)==len(part)*2-1 and all(x<m<y for x,m,y in zip(part,rlist[1::2],part[1:]))
  for case in z['settings']:
   cells+=len(rlist)
   H=F(case['H']);d=F(case['d']);mask=case['mask']
   assert len(mask)==len(rlist)
   valid=[t for t,b in zip(rlist,mask) if b!='0']
   assert case['hit']==(bool(valid)and(min(valid)>1 or max(valid)<1)and '3'in mask)
   if 'max' not in case:
    assert not any(m in '23'for m in mask)
    continue
   assert len(case['range'])==sum(m in '23'for m in mask)
   assert min(F(t[0])for t in case['range'])==F(case['min']['W'])
   assert max(F(t[1])for t in case['range'])==F(case['max']['W'])
   for name in ['min','max']:
    v=case[name];r=F(v['r']);b=F(v['beta']);a=F(v['alpha'])
    assert 1/H<=b<=H and r in valid
    g={};sp=[]
    for j,t in enumerate((A,B)):
     y=list(map(F,v['fit'][j]));D=max(u for x,l,u,m in t)-min(l for x,l,u,m in t)
     assert len(t)==len(y)
     sp.append(D*(b if j else 1))
     for (x,l,u,m),h in zip(t,y):
      assert l-d*D<=h<=u+d*D
      if not x and z['pin']:assert h==m
      if j:x/=r;h=a+b*h
      assert g.setdefault(x,h)==h
    assert [g[x]for x in sorted(g)]==sorted(g.values())
    p=max(low,top/r);q=min(A[-1][0],B[-1][0]/r)
    assert q>=2*p and F(v['fold'])==q/p
    assert F(v['W'])==(g[q]-g[p])/max(sp)
    n+=1
 return n,cells
def lp():
 def code(name,col):
  return next(k for k,p in S.items()if p['sheet']==name and p['ys'][0]==col[0]and p['ys'][-1]==col[-1] and not p['restore'])
 err=[];counts=0;seen=set()
 for q in G['pairs']:
  a,b=[code(q['sheet'],q[c])for c in ('first','second')]
  t=next(p for p in R.values()if p['group']in ('target','background','vector','blank')and {a,b}=={p['a'],p['b']})
  order=1 if a==t['a']else -1
  v=t['settings'][int(q['H']==2)]
  assert F(str(q['H']))==F(v['H'])and F(str(q['d']))==F(v['d'])
  reps=G['tables'][q['sheet']]['representatives']
  assert t['rs']==reps
  if order<0:assert all(F(x)*F(y)==1 for x,y in zip(reps[::2],reps[::-2]))
  for j,m in enumerate(['free','pin','flat']):
   assert q[m]['mask'][::order]==''.join('1'if int(x)>j else '0'for x in v['mask'])
  seen.add((t['id'],v['H']))
  counts+=len(reps)
  rr=q['per_feasible_cell_W'][::order]
  assert len(rr)==len(v.get('range',[]))
  err.extend(abs(float(F(x))-y)for i,j in zip(v.get('range',[]),rr)for x,y in zip(i,j))
 assert len(seen)==36 and counts==G['total_evaluated'] and max(err)<1e-9
 return dict(exact_LP_cases=len(seen),exact_LP_cells=counts,checked_W_extrema=len(err),max_W_error=max(err),max_LP_error=G['maximum_error'])
def collapse(A,B,H,d,e,T,free=False):
 # r at its upper limit. Direct order test in raw units via intercept elimination.
 r=B[-1][0]/(2*A[1][0])
 start=A[1][0];end=2*start
 def pts(C,r,Q):
  out=[];D=max(u for x,l,u,m in C)-min(l for x,l,u,m in C)
  for x,l,u,m in C:
   x/=r
   if x or free:l-=D*d;u+=D*d
   else:l=m-e*Q;u=m+e*Q
   out.append((start if start<=x<=end else x,l,u))
  return out
 a=pts(A,F(1),T[0]);b=pts(B,r,T[1])
 for v in (a,b):
  if any(l>u for x,l,h in v for y,j,u in v if x<=y):return False
 left=[(l,w)for x,l,u in a for y,v,w in b if x<=y]
 right=[(u,v)for x,l,u in a for y,v,w in b if x>=y]
 m,n=1/H,H
 for l,w in left:
  for u,v in right:
   if w>v:m=max(m,(l-u)/(w-v))
   elif w<v:n=min(n,(l-u)/(w-v))
   elif l>u:return False
   if m>n:return False
 return True
def check_limits():
 data=get('anchor')['edge']
 tab=sheet('49000','Figure1d')
 count=Counter()
 for key,o in data.items():
  k,i=key.rsplit('_',1);t=R[k]
  if t['group']not in ('target','background','vector','blank','positive'):continue
  A,B=[raw(t[c],t['mode'],l)for l,c in enumerate('ab')]
  q=t['settings'][int(i)];H,d=F(q['H']),F(q['d'])
  D=[max(u for x,l,u,m in C)-min(l for x,l,u,m in C) for C in [A,B]]
  for stat in ('e','k'):
   if stat=='k'and t['group']!='positive':continue
   T=D if stat=='e'else [tab['DGJMPS'[int(t[c][1])]+'5']for c in 'ab']
   def ok(e,free=False):return collapse(A,B,H,d,e,T,free)or collapse(B,A,H,d,e,T[::-1],free)
   assert ok(F(0),True)==o['free']
   if o[stat]is not None:
    e=F(o[stat])
    assert ok(e)
    if e>0:assert not ok(max(F(0),e-F(1,10**13)))
   else:assert not ok(F(10**6))
   count[stat]+=1
 return dict(count)
def locked():
 for t in get('locked'):
  s=list(map(F,t['scales']));H=F(t['H']);d=F(t['d']);r=F(t['r'])
  assert max(s)/min(s)<=H and s[0]==1 and r>1
  X=[raw(k,'raw',i)for i,k in enumerate(t['names'])]
  D=[max(u for x,l,u,m in C)-min(l for x,l,u,m in C)for C in X]
  for w in t['examples']:
   g={}
   for i,(rows,fit)in enumerate(zip(X,w['fit'])):
    assert len(fit)==len(rows)
    for (x,l,u,m),v in zip(rows,map(F,fit)):
     assert l-d*D[i]<=v<=u+d*D[i]
     h=(v-rows[0][3])*s[i];p=x/r if i else x
     if not x:assert h==0
     assert g.setdefault(p,h)==h
   assert sorted(g.values())==[g[x]for x in sorted(g)]
   for i in range(1,4):
    a=X[0][1][0];b=X[i][-1][0]/r
    assert b/a==80 and (g[b]-g[a])/max(D[0],D[i]*s[i])==F(w['W'])
if __name__=='__main__':
 assert __debug__
 n,cells=crosscheck()
 r=lp();r.update(witnesses=n,order_cells=cells,threshold_checks=check_limits())
 locked()
 dump('audit.json',r)
 print(r)
