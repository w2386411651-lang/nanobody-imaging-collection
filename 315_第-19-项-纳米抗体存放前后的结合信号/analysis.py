from model import *
def save(name,v):
 Path(name+'.json').write_bytes((json.dumps(v,indent=1,allow_nan=False)+'\n').encode())
def write(name,head,rows):
 with Path(name+'.csv').open('w',newline='')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(rows)
def fit(data,fixed=None):
 a,b,s,k,t=interval(data)
 out=dict(lo=a,hi=b,s=s,lower=k,upper=t)
 if fixed is not None:
  out['forced_s']=sqrt(max(1,a/fixed,fixed/b))
 return out
def apply(data,s):return [((a/s,b*s),(l/s,u*s),k) for (a,b),(l,u),k in data]
def common(data,mode,force):
 ans=fit(data,force)
 # One native trace per time/rank must use the same realisation across all groups.
 if mode!='age':
  keys={tuple(k[1:])for x,y,k in data}
  groups=[[y for x,y,k in data if tuple(k[1:])==t] for t in keys]
  s=max(sqrt(max(l for l,h in g)/min(h for l,h in g))for g in groups)
  ans['same_native_s']=s
  ans['s']=max(s,ans['s'])
  if force is not None:ans['forced_s']=max(s,ans['forced_s'])
 return ans
def adjust(data):
 l=1.;h=interval(data)[2]
 for _ in range(55):
  r=(l+h)/2
  a,b,_,_=affine(apply(data,r))
  if b>=a:l,h=l,r
  else:l=r
 a,b,m,n=affine(data)
 expanded=apply(data,h)
 j,k,_,_=affine(expanded);g=(j+k)/2
 low=max(y[0]-g*x[1]for x,y,t in expanded)
 high=min(y[1]-g*x[0]for x,y,t in expanded)
 assert low<=high+1e-8
 return dict(lo=a,hi=b,lower=m,upper=n,s=h,fit=[g,(low+high)/2])
def reverse(rows):
 out=[]
 for u,v in combinations(rows,2):
  a,b,k=u;c,d,l=v
  if k[1:]!=l[1:]:continue
  if a[0]>c[1]and b[1]<d[0]:out.append([k[0],l[0],*k[1:],a[0]/c[1],d[0]/b[1]])
  if c[0]>a[1]and d[1]<b[0]:out.append([l[0],k[0],*k[1:],c[0]/a[1],b[0]/d[1]])
 return out
def contrast(ts,**kw):
 out={}
 for i,j in combinations([1,2,3],2):
  v=[]
  for t in ts:
   for a,b in zip(pairs(i,t,**kw),pairs(j,t,**kw)):
    l,h=ratio(a);r,u=ratio(b)
    v.append((r/h, u/l if l else inf,[t,a[2][2]]))
  k=max(v);m=min(v,key=lambda z:z[1])
  out[str(j)+'/'+str(i)]=dict(lo=k[0],hi=m[1],low_cell=k[2],high_cell=m[2])
 return out
def compare(rows):
 a,b,n,m=affine(rows)
 return dict(scale=fit(rows),affine=adjust(rows))
def shift10(i,t):
 # absolute loss expressed as a fraction of the native signal
 x=unit('N',t);a=unit('P'+str(i),t);b=unit('L'+str(i),t)
 v=[(p-q)/r for p,q,r in product(a,b,x)]
 return min(v),max(v)
def permcheck(rows):
 count=0
 for y in permutations([y for x,y,w in rows]):
  a,b,_,_=affine([(x,z,k)for (x,_,k),z in zip(rows,y)])
  count+=int(b>0 and a<=b)
 return count
def decode():
 r=json.loads(Path('compact.json').read_bytes())
 details=[]
 for i,t in product([1,2,3],times):
  for src in ['full','held']:
   c=r[src]['hinge']['coeff'];a=b=0
   for x,y,(g,u,k)in pairs(i,t)[::-1]:
    v=exp(([0]+c[:2])[i-1]+c[k+1]+min(t-120,0)*c[9]/100+max(t-120,0)*c[10]/100)
    need=max(1,sqrt(max(y[0]/x[1]/v,x[0]*v/y[1])))
    s=1 if src=='full'else r[src]['hinge']['test_s']
    assert need<=s+1e-8
    a=max(a,b/v,x[0]/s,y[0]/v/s);b=a*v
    assert a<=x[1]*s+1e-8 and b<=y[1]*s+1e-8
    details.append([src,i,t,k,*x,*y,v,a,b,need])
 return details
def main():
 ans={};timepoints={}
 for i in [1,2,3]:
  row={}
  for mode,force in [('fresh',.3),('age',.9),('net',None)]:
   v=pairs(i,100,mode)
   row[mode]=dict(scale=fit(v,force),affine=adjust(v),edge=fit(pairs(i,'edge',mode,[1]),force),without_first=compare(v[1:]),leave_out=[compare(v[:j]+v[j+1:])for j in range(7)])
  row.update(change={str(t):shift10(i,t)for t in (100,'edge')},free_permutations=permcheck(pairs(i,100)))
  ans[i]=row
  for t in times:
   v=pairs(i,t);z=compare(v)
   z['no_first']=compare(v[1:]);timepoints[f'{i}/{t}']=z
 shared={}
 for mode,c in [('age',.9),('net',None),('fresh',.3)]:
  shared[mode]=dict(main=common(stack(mode=mode),mode,c),without_first=common(stack(mode=mode,ranks=range(2,8)),mode,c),
    edge=common(stack(['edge'],mode=mode,ranks=[1]),mode,c),all=common(stack(times,mode=mode),mode,c))
 tests={}
 for e,cut,sec in [(2.5,32,3),(1.5,32,3),(4.5,32,3),(6.5,32,3),(2.5,24,3),(2.5,40,3),(2.5,32,5)]:
  kw=dict(e=e,cut=cut,sec=sec);r=stack(times,**kw)
  conflict=[];one=[]
  for i in [1,2,3]:
   vv=pairs(i,100,**kw)
   one.append(compare(vv))
   conflict.append([t for t in times if (z:=affine(pairs(i,t,**kw)))[0]>z[1]])
  tests[f'{e}/{cut}/{sec}']=dict(main=one,affine_fail=conflict,sign=reverse(r),contrast=contrast([100],**kw),edge=[fit(pairs(i,'edge',ranks=[1],**kw))for i in [1,2,3]])
 v=stack(times)
 g=graph(v)
 h=graph(stack())
 vb=[]
 for ts in ([100],times):
  r=stack(ts)
  for key in [lambda k:0,lambda k:k[1],lambda k:k[2],lambda k:tuple(k[1:])]:
   q=graph(r,key);vb.append({a:q[a]for a in ['s','rows','limiting']})
 save('analysis',dict(primary=ans,section=timepoints,common=shared,sensitivity=tests,
  cross100=contrast([100]),cross=contrast(times),factor=vb,full=g,single=h))
 write('witness','case group seconds rank xlo xhi ylo yhi factor x y s_local',decode())
 write('readings','panel seconds rank top bottom lower upper',
  [[n,t,k,*raw[n,str(t),k,32,3],*unit(n,t,k)]for n,t in product(ax,times+['edge'])for k in range(1,2 if t=='edge'else 8)])
 write('reversals','early_higher late_higher seconds rank early_min_ratio late_min_ratio',reverse(v))
if __name__=='__main__':main()
