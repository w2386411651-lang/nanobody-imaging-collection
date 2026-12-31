"""Scale feasibility for incomplete positive response panels. Standard library only."""
from math import log,exp,inf,isclose
from itertools import product,permutations
from pathlib import Path
import csv,json
def save(stem,obj):
 Path(stem+'.json').write_bytes((json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode())
def read(stem):
 with open(stem+'.csv',encoding='utf8')as f:return list(csv.DictReader(f))
bands={(v['src'],v['key'],int(v['off']),int(v['cut']),int(v['radius'])):
  tuple(float(v[k]) for k in ['zero','scale','top','bottom']) for v in read('readings')}
early=list(range(-10,-4));late=list(range(10,40));alloff=early+[0]+late
def intervals(key,d,src='hull',cut=220,radius=2,e=4):
 tags=['pdf','png']if src=='hull'else [src]
 found=[]
 for token in tags:
  h=bands.get((token,key,d,cut,radius))
  if not h:return
  z,u,top,bottom=h
  w=(1.5+e)*(2 if token=='png'else 1)
  l,b=max(0,(z-bottom-w)/u),(z-top+w)/u
  if key[2:]=='bE':l=0
  found.append((l,b))
 return min(l for l,b in found),max(b for l,b in found)
def panels(group='A',off=None,rank=7,omit=(),strict=False,**kw):
 response={}
 names={'aL':6.25 if strict else 6.3,'aD':12.5 if strict else 13,'bU':200,'bJ':100,'bE':{7:200,6:100,None:None}[rank]}
 for d in alloff if off is None else off:
  for tag in names:
   if names[tag]is None:continue
   for i,t in enumerate('037'):
    if (tag in ['bU','bJ']and i)or(tag=='bE'and not i):continue
    name=group+t+tag
    if name in omit or str(d)+name in omit:continue
    pair=intervals(name,d,**kw)
    if not pair:continue
    response.setdefault((tag[0],d),[]).append((i,names[tag],*pair,name))
 return response
def domain(group,mode='center'):
 c,m={'A':([100,88],[92,70]),'B':([50,25],[42,9])}[group]
 out=[(1.,1.)]
 for x,y in zip(c,m):
  if mode in ('C','M','flat'):
   z={'C':x/100,'M':y/100,'flat':1.}[mode]
   out.append((z,z))
  else:
   w=0 if mode=='center'else .5+float(mode)
   out.append(((y-w)/(x+w),(y+w)/(x-w)))
 return out
def compress(pan):
 z={}
 for (tag,d),a in pan.items():
  for j,v,l,_,left in a:
   if l<=0:continue
   for i,x,_,u,right in a:
    key=j,i,v/x
    b=log(u/l)
    if key not in z or b<z[key][0]:z[key]=(b,[d,left,right])
 return [(j,i,t,b,who)for (j,i,t),(b,who)in z.items()]
def solve(edges,q,p=1,fixed=False):
 # For a q box return a lower bound by relaxing edges independently.
 box=isinstance(q[0],tuple)
 n=1 if fixed else 3
 w=[[inf]*n for _ in range(n)];why={}
 for j,i,t,b,who in edges:
  f=1 if i==j else (q[j][1]/q[i][0]if box else q[j]/q[i])
  r=t*f
  if p is None and r>1+1e-12:continue
  a=b+(max(0,log(r))*p if p is not None else 0)
  k,h=(0,0)if fixed else (j,i)
  if a<w[k][h]:w[k][h]=a;why[k,h]=who
 m=0.;pair=[]
 for seq in ([(0,)]if fixed else [(0,),(1,),(2,),(0,1),(0,2),(1,2),(0,1,2),(0,2,1)]):
  nodes=list(zip(seq,seq[1:]+seq[:1]))
  v=-sum(w[j][i]for j,i in nodes)/(2*len(seq))
  if v>m:m=v;pair=[why[j,i]for j,i in nodes]
 result={'s':exp(m),'cycle':pair}
 if box:return result
 if fixed:gs=[1.]*3
 else:
  dist=[0.]*3
  for _ in range(n):
   for j in range(n):
    for i in range(n):dist[i]=min(dist[i],dist[j]+w[j][i]+2*m)
  gs=[exp(x-dist[0])for x in dist]
 result.update(g=gs,q=q);return result
def knots(pan,fit,p=1):
 g,q,s=[fit[k]for k in ['g','q','s']]
 vals=[]
 for (tag,d),a in pan.items():
  for i,x,lo,hi,name in a:
   y=max(l/s/g[j]*(min(1,q[i]*x/(q[j]*v))**p if p is not None else int(q[j]*v<=q[i]*x+1e-10))for j,v,l,u,_ in a)
   assert lo/s-2e-8<=g[i]*y<=hi*s+2e-8,(tag,d,name,lo,hi,g[i]*y)
   vals.append([d,name,x*q[i],y,g[i]*y,lo,hi])
 return vals
def best(edges,box,p=1,fixed=False):
 pts=list(product(*[sorted(set(t))for t in box]))
 z=min((solve(edges,q,p,fixed)for q in pts),key=lambda r:r['s'])
 lb=solve(edges,box,p,fixed)['s']
 z['lower']=lb;z['certified']=abs(z['s']-lb)<1e-10
 return z
def subpanels(pan,tag=None,section=None):
 return {(k,d):v for (k,d),v in pan.items()if (not tag or tag==k) and (section is None or d==section)}
def summary(pan,box,p=1):
 z=compress(pan)
 out={'common':best(z,box,p),'fixed':best(z,box,p,True)}
 for tag in 'ab':
  out[tag]=best(compress(subpanels(pan,tag)),box,p)
 return out
