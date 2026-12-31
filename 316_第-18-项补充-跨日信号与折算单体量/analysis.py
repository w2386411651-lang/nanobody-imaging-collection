from model import *
more=list(range(50,106,5))
sparse=[-10,-5,0,*range(10,40,5)]
def addmore():
 for row in read('additional'):
  key=(row['src'],row['key'],int(row['off']),220,2)
  values=tuple(float(row[k])for k in ['zero','scale','top','bottom'])
  if key in bands:assert bands[key]==values,(key,bands[key],values)
  bands[key]=values
def low(off,src='hull',strict=False,red=True):
 xs=dict(zip('RLD',[3.125,6.25,12.5] if strict else [3.1,6.3,13]))
 return {('a',d):[(i,x,*intervals('B'+t+'a'+n,d,src),'B'+t+'a'+n)for i,t in [(1,'3'),(2,'7')] for n,x in xs.items()if red or n!='R']for d in off}
def ratio_bounds(pan,p,g=1.):
 lo=0;hi=inf;wlo=whi=None
 for j,i,t,b,w in compress(pan):
  a=exp(-b)*([1,1,g][i]/[1,1,g][j])
  if a<=1+1e-12:continue
  assert j!=i or (t>1 if p is None else a<=t**p+1e-10),w
  v=(1 if p is None else a**(1/p))/t
  if j==2 and i==1 and v>lo:lo=v;wlo=w
  if j==1 and i==2 and 1/v<hi:hi=1/v;whi=w
 return dict(lo=lo,hi=hi,fromLo=wlo,fromHi=whi)
def stats(off,x='B7aD',y='B3aL',**kw):
 z=[(d,intervals(x,d,**kw)[0],intervals(y,d,**kw)[1]) for d in off]
 v=[a/b for d,a,b in z]
 return dict(n=len(off),pos=sum(t>1 for t in v),L=max(v),weak=min(v),cross=min(a for d,a,b in z)/max(b for d,a,b in z),
  peaks=[d for (d,a,b),t in zip(z,v)if t==max(v)],exceptions=[d for (d,a,b),t in zip(z,v)if t<=1])

def joint(pans,boxes,p):
 zz=list(map(compress,pans))
 def get(qs,box=False):
  edges=[]
  for z,q in zip(zz,qs):
   for j,i,t,b,w in z:
    f=1 if i==j else (q[j][1]/q[i][0] if box else q[j]/q[i])
    edges.append((j,i,t*f,b,w))
  ans=solve(edges,[1.]*3,p)
  ans.update(q=qs)
  return ans
 r=min((get(qs) for qs in product(*(product(*b)for b in boxes))),key=lambda a:a['s'])
 r['lower']=get(boxes,True)['s']
 r['certified']=abs(r['s']-r['lower'])<1e-10
 for pan,q in zip(pans,r['q']):knots(pan,dict(r,q=q),p)
 return r
def relaxed(doses):
 z=dict(zip('RLD',doses))
 return {k:[(i,z[n[-1]],l,u,n)for i,x,l,u,n in v]for k,v in low(alloff+more).items()}
def frontier(pan,r,p):
 lo,hi=0,inf
 for j,i,t,b,w in compress(pan):
  x=t*(r if j==2 else 1)/(r if i==2 else 1)
  if p is None and x>1+1e-12:continue
  a=exp(-b)/(max(x,1)**(p or 0))
  if (j,i)==(2,1):lo=max(lo,a)
  elif (j,i)==(1,2):hi=min(hi,1/a)
  else:assert a<=1+1e-10
 return lo,hi
def width(r):
 l,h=0,6
 for _ in range(60):
  x=(l+h)/2
  if (9+x)*(50+x)/((25-x)*(42-x))>=r:h=x
  else:l=x
 return h
def cutoffs(r):
 # Additional percentage points after allowing half a unit in each entry
 return dict(w=width(r),extra=width(r)-.5,M7=r*24.5*41.5/50.5-9.5,
  C3=r*24.5*41.5/9.5-50.5,M3=41.5-9.5*50.5/24.5/r,C7=24.5-9.5*50.5/41.5/r)
def shorter(pan,box):
 # Each violated cycle in the relaxed graph must lose at least one section.
 def go(skip,budget):
  z=compress({k:v for k,v in pan.items()if k[1]not in skip})
  f=best(z,box)
  if f['s']<=1+1e-11:return skip
  if budget==0:return
  b=solve(z,box)
  assert b['s']>1+1e-11
  for d in sorted({w[0]for w in b['cycle']}):
   r=go(skip+[d],budget-1)
   if r is not None:return r
 for i in range(38):
  s=go([],i)
  if s is not None:return s
def a_details(src):
 box=domain('A',0);pa=panels('A',src=src)
 def by(off):return best(compress({k:v for k,v in pa.items()if k[1]in off}),box)
 lg=max(intervals('A7aD',d,src)[0]/intervals('A0aD',d,src)[1] for d in alloff)
 br=min(intervals('A7bE',d,src)[1]/intervals('A0bU',d,src)[0]for d in alloff)
 pm=log(br/lg)/log(box[2][0])
 fm=best(compress(pa),box,pm)
 assert abs(fm['s']-1)<1e-10;knots(pa,fm,pm)
 fixedbox=[(x,x)for x in fm['q']]
 single=[best(compress(subpanels(pa,section=d)),fixedbox)for d in alloff]
 for d,q in zip(alloff,single):knots(subpanels(pa,section=d),q)
 sep=[best(compress(subpanels(pa,tag)),fixedbox)for tag in 'ab']
 assert max(t['s']for t in sep)==1
 return dict(low=lg,high=br/box[2][0],pmin=pm,at_min=fm,
  one={d:by([d])['s']for d in alloff},single_shared_q=[t['s']for t in single],sep=sep,
  deletions={d:by([i for i in alloff if i!=d])['s']for d in alloff},fewest=shorter(pa,box),
  blocks={k:by(ds)for k,ds in [('early',early),('100',[0]),('late',late),('sparse',sparse)]})
def csvout(stem,columns,data):
 with open(stem+'.csv','w',newline='',encoding='utf8')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(columns.split());w.writerows(data)
def sensitivity():
 ans=[]
 for cut,radius,e in [(195,2,4),(235,2,4),(220,1,4),(220,3,4)]+[(220,2,k)for k in range(0,10)]:
  kw=dict(cut=cut,radius=radius,e=e);a=panels('A',**kw)
  t=stats(alloff,**kw)
  ans.append(dict(**kw,A_count=sum(map(len,a.values())),A=best(compress(a),domain('A',0)),B=t))
 return ans
def shift():
 # Allow a separate local timing error for each trace within a sampled block.
 pa=panels('A');out={}
 for r in [0,1,2,5,40]:
  broad={}
  for (k,d),v in pa.items():
   block=early if d in early else late if d in late else [0]
   for i,x,l,h,n in v:
    u=[intervals(n,e)for e in block if abs(e-d)<=r]
    broad.setdefault((k,d),[]).append((i,x,min(a for a,b in u),max(b for a,b in u),n))
  f=best(compress(broad),domain('A',0))
  knots(broad,f)
  out[r]=f
 return out
def run():
 addmore()
 base={};aj={};scenario={}
 for src in ['pdf','png','hull']:
  aj[src]=a_details(src)
  for group,strict,mode,p in product('AB',[False,True],['center',0,1,2,'C','M'],[None,1]):
   pan=panels(group,src=src,strict=strict);assert sum(map(len,pan.values()))==370
   z=summary(pan,domain(group,mode),p)
   for k,f in z.items():
    assert f['certified'];knots(subpanels(pan,k)if k in ('a','b')else pan,f,p)
   base[f'{src}/{group}/{int(strict)}/{mode}/{p}']=z
 for k,rank,p,m in product('AB',[7,6,None],[None,1],[0,1,2]):
  pan=panels(k,rank=rank);z=best(compress(pan),domain(k,m),p);knots(pan,z,p)
  scenario[f'{k}/{rank}/{p}/{m}']=z
  if k=='A':
   j=joint([panels(x,rank=rank)for x in 'AB'],[domain(x,m)for x in 'AB'],p)
   assert j['certified'];scenario[f'shared/{rank}/{p}/{m}']=j
 save('primary',dict(grid=base,A=aj,assumptions=scenario,sensitivity=sensitivity(),timing=shift()))
 view={}
 for src in ['pdf','png','hull']:
  for region,off in [('original',alloff),('early',early),('100',[0]),('late',late),('sparse',sparse),('extra',more),('all',alloff+more)]:
   view[src+'/'+region]=dict(DL=stats(off,src=src),LR=stats(off,'B7aL','B3aR',src=src))
 raw=[]
 for d in alloff+more:
  for x,y in [('B7aD','B3aL'),('B7aL','B3aR')]:
   a,b=intervals(x,d);l,h=intervals(y,d)
   raw.append([d,'extra'if d in more else 'original',x,y,a,b,l,h,a/h,int(a>h)])
 csvout('pairs','offset set day7 day3 lower7 upper7 lower3 upper3 lower_ratio separated',raw)
 b=domain('B',0);r0=b[2][0]/b[1][1];r1=b[2][1]/b[1][0]
 ext={};witness=[]
 def keep(name,panel,f,p):
  for v in knots(panel,f,p):witness.append([name,*v])
 for label,pan in [('print',low(alloff+more)),('strict',low(alloff+more,strict=True)),
  ('two',low(alloff+more,red=False)),('loose',relaxed([3.05,6.35,13.5])),('loose2',relaxed([3.05,6.25,13.5]))]:
  for p in [None,1]:
   bounds=ratio_bounds(pan,p)
   gmin,gmax=frontier(pan,r1,p)
   assert 1<gmin<=gmax
   name=f'{label}/{p}'
   fit=dict(g=[1,1,gmin],q=[1,b[1][0],b[2][1]],s=1)
   keep(name+'_gain',pan,fit,p)
   fixed=dict(g=[1,1,1],q=[1,b[1][0],b[2][1]],s=gmin**.5)
   keep(name+'_vertical',pan,fixed,p)
   w=width(bounds['lo'])+(1e-7 if p is None else 0)
   horiz=dict(g=[1,1,1],q=[1,(42-w)/(50+w),(9+w)/(25-w)],s=1)
   keep(name+'_horizontal',pan,horiz,p)
   ext[name]=dict(bounds=bounds,threshold=cutoffs(bounds['lo']),gmin=gmin,gmax=None if gmax==inf else gmax,fit=fit,fixed=fixed,horizontal=horiz)

 # Use one common gain for the enlarged panel and the original controls, beta caps included.
 both=panels('B')
 for k,v in low(alloff+more).items():
  both.setdefault(k,[]).extend(w for w in v if w[-1]not in {x[-1]for x in both[k]})
 fit=best(compress(both),domain('B','center'),1)
 assert fit['s']==1 and isclose(fit['g'][2]/fit['g'][1],ext['print/1']['gmin'])
 keep('all_B',both,fit,1)
 for m in [0,.15,.23,.8,1,2]:
  for p in [None,1]:
   z=best(compress(both),domain('B',m),p,True)
   assert z['certified']
   keep(f'all_B_{m}_{p}',both,z,p)
   ext[f'all_B/{m}/{p}']=z
 for p in [None,1]:
  z=base['hull/A/0/0/'+str(p)]['common']
  keep(f'A_{p}',panels('A'),z,p)
 csvout('witness','case offset key input signal calibrated lower upper',witness)
 save('results',dict(summary=view,ratio=[r0,r1],scenarios=ext,all_B=fit,N_B=sum(map(len,both.values()))))
 print('Generated primary.json, results.json, pairs.csv and witness.csv.')
if __name__=='__main__':run()
