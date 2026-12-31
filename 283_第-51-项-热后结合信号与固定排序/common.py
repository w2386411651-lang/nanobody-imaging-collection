"""Published plot audit, no interpolation of unidentifiable series."""
import csv,itertools,math,statistics
from pathlib import Path
from itertools import combinations,product
def read(n):return list(csv.DictReader(Path(n+'.csv').read_text(encoding='utf-8-sig').splitlines()))
def emit(n,head,records):
 with Path(n+'.csv').open('w',newline='',encoding='utf8')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(head.split())
  for r in records:w.writerow([format(x,'.10f')if type(x)==float else x for x in r])
def mean(v):
 v=list(v);return sum(v)/len(v)
panel={'G':[25,37,45,55,65,75,85,95],'H':[10,20,30,40,50,60],'I':[10,20,30,40,50,60]}
blue=['LS','LD','BS','BD']
allseries=blue+['PS','PD','R']
em={r['series']:float(r['Tm'])for r in read('source/transitions')}
pairs=[('LS','LD'),('BS','BD'),('BS','LS'),('BD','LD'),('BS','LD'),('LS','BD')]
assert all(em[a]>em[b]for a,b in pairs)
Y={'G':4656.5,'H':4657.,'I':4657.}
K={'G':150,'H':150,'I':90}
def convert(p,y,a=0,b=0):return K[p]*(Y[p]+a-y)/(Y[p]+a-3617-b)
def corners(e):return product([-e,e],repeat=2)
def ybound(p,l,h,e=2):
 v=[convert(p,y,a,b)for a,b in corners(e)for y in(l,h)]
 return min(v),max(v)
def bounds(p,j):
 v=[(int(r['first']),int(r['last']))for r in spans if r['panel']==p and r['pos']==str(j)]
 return v
spans=read('source/bands')
double={(r['panel'],int(r['pos']),r['series']):[float(r[q])for q in ('first','second')]for r in read('source/double')}
def obtain(p,j,s,e=2):
 if (p,j,s)in double:
  u=double[p,j,s];l=min(u);h=max(u)
  return (convert(p,mean(u)),*ybound(p,l-e,h+e,e),'mark',l,h)
 if s in blue:
  v=bounds(p,j)
  if (p,j)==('G',1):l,h=v[0]
  elif s=='LD'and p=='G'and j in (5,6):l,h=v[0]
  elif s=='BD'and (p,j)in [('G',8),('I',2),('I',3)]:l,h=v[-1]
  else:raise AssertionError((p,j,s))
  return ('',*ybound(p,l-e,h+e,e),'shared',l,h)
 return ('','','','unresolved','','')
def point(p,j,s,e=2):return obtain(p,j,s,e)[1:3]
def subtract(A,B):return A[0]-B[1],A[1]-B[0]
def diff(p,j,a,b,e=2):
 # Same panel, common axis. Work in pixel gaps, retaining dependence.
 L,H=obtain(p,j,a,e)[4:];l,h=obtain(p,j,b,e)[4:]
 if l==''or L=='':return '',''
 v=[K[p]*d/(Y[p]-3617+z)for d in (l-H-2*e,h-L+2*e)for z in (-2*e,2*e)]
 return min(v),max(v)
def pos(p):return range(1,len(panel[p])+1)
def groupgap(p,j,edge,e=2):
 v=bounds(p,j);top=v[:edge];bottom=v[edge:]
 return (top[0][0]-e,top[-1][1]+e,bottom[0][0]-e,bottom[-1][1]+e)
