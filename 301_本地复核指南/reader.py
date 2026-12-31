"""Statistical audit. Read exact decimal values from the published worksheets."""
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as E
from fractions import Fraction as F
from functools import lru_cache
from string import ascii_uppercase as ABC
from hashlib import sha256
from itertools import combinations
from collections import Counter
import json,csv,math
HASH={
 '10706':'8cfa67f4c8bf3e0b0e3e02b5fb5c18934d07329c5e80b7e3fab87692c15290de',
 '14889':'6521d7137ac7adadc435af909d24aaef3801f7e95214959a982967bb7e982284',
 '9222':'02092757db72a3c26788534fc3e706d694983eb2503f3dd4ce3fe1dfc1a74ce4',
 '80055':'b70abfab54e961ba0c7d7afad2c88ccd5d3e7d860d29eb09f8328f0e8cf1c420',
 '52947':'17ab0bc2e9cf300b96bfed899819889ef25bd03420b60cca3547f3e6fd1a8666',
 '10714':'3177712db4b81a00a8c1f059ad65bacc52eed569b8fa93c906f5e75f2bce4dfd'}
SET=[(F(5,2),F(17,100)),(F(2),F(21,100))]
def dump(name,d):Path(name+'.json').write_bytes((json.dumps(d,indent=1,default=str,ensure_ascii=False,allow_nan=False)+'\n').encode())
def get(name):return json.loads(Path(name+'.json').read_bytes())
def write(name,head,rows):
 with open(name+'.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.writer(f);w.writerow(head.split());w.writerows(rows)
def col(n):return (''if n<26 else 'A')+ABC[n%26]
@lru_cache(None)
def sheet(k,title):
 p=next(Path('source').glob('*_'+k+'_*xlsx'))
 assert sha256(p.read_bytes()).hexdigest()==HASH[k]
 with ZipFile(p) as z:
  rel={i.get('Id'):i.get('Target')for i in E.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
  st=[''.join(v.text or ''for v in a.findall('.//{*}t'))for a in E.fromstring(z.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml'in z.namelist()else[]
  item=next(q for q in E.fromstring(z.read('xl/workbook.xml')).findall('.//{*}sheet')if q.get('name')==title)
  t=rel[item.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id')]
  cells=E.fromstring(z.read(t[1:]if t.startswith('/')else 'xl/'+t)).findall('.//{*}c')
  d={};f=[]
  for c in cells:
   a=c.get('r');v=c.findtext('{*}v')
   if c.find('{*}f')is not None:f.append(a)
   if v!=None:d[a]=st[int(v)]if c.get('t')=='s'else F(v)if c.get('t')in ('n',None)else v
  return d,f
LAYOUT=[('huNb1',8,15,5),('huNb21',20,26,5),('huNb1-huNb1',31,37,6),('Adalimumab',43,50,6)]
def raw(d,cols,j):return [d[c+str(j)]for c in cols]
def families():
 P={}
 def include(key,kind,k,tab,colx,cols,start,stop,sign=1,axis='direct'):
  d,form=sheet(k,tab);r=[]
  for j in range(start,stop+1):
   if not any(c+str(j)in d for c in cols):continue
   y=raw(d,cols,j);x=d[colx+str(j)]
   if axis=='log':x=F(0) if x==-12 else F(10)**int(x)
   assert all(isinstance(t,F)for t in [x,*y])
   r.append((x,j,[sign*z for z in y]))
  r.sort()
  assert key not in P and len(r)>=4 and len(set(x for x,j,y in r))==len(r)
  assert r[-1][0]>=2*r[int(r[0][0]==0)][0]
  P[key]=dict(kind=kind,book=k,sheet=tab,xcol=colx,columns=cols,sign=sign,axis=axis,rows=r)
 for a,(name,j,k,t)in enumerate(LAYOUT):
  for b in range(3):
   start=t+1+6*b
   include('T'+str(a+1)+str(b+1),'tnf'if a<3 else 'tnf_control','10706','Figure2g-j',col(t),[col(start+x)for x in range(3)],j,k,-1)
  include('S'+str(a+1),'S4'if a<3 else 'S4_control','10706','FigureS4','A',list(ABC[1+4*a:5+4*a]),7,16,-1)
 for s in 'bc':
  for b,c in enumerate(['CDE','FGH','IJK']):
   include('K'+s+str(b+1),'KOR'if s=='b'else 'KOR_assumed','14889','Figure 1'+s,'B',list(c),4,11,-1 if s=='b'else 1,'log')
 for a,c in enumerate(['BCD','EFG','HIJ','KLM','NOP']):include('U'+str(a),'old_Yu','52947','Fig 1b','A',list(c),4,9)
 for a,c in enumerate(['BC','GH','LM']):include('C'+str(a+1),'old_T27','10714','Figure1 a,b,c,d,e','AFK'[a],list(c),31,40)
 for q in 'CDE':
  for i,c in enumerate(['BCD','EFG']):
   include('R4'+q+str(i+1),'R','80055','Figure 4'+q,'A',list(c),6,16)
 for i,c in enumerate(['BCD','EFG','HIJ']):include('R2C'+str(i+1),'R','80055','Figure 2C','A',list(c),5,15)
 for id in '23':
  for a in range(11):
   include('P'+id+'_'+str(a+1),'P'if a!=10 else 'P_blank','9222','Fig 2D PV'+id+' ELISA','A',[col(1+3*a+x)for x in range(3)],2,12)
 for i,(q,c)in enumerate([('A','BCD'),('A','EFG'),('A','HIJ'),('L','MNO'),('Q','RST')]):
  include('P3D'+str(i+1),'P'if i!=2 else 'P_blank','9222','Fig 3D',q,list(c),2,12)
 return P
def mean(a):return sum(a)/len(a)
def var(a):return sum((x-mean(a))**2 for x in a)/(len(a)-1)
def audit():
 p=families();d,_=sheet('10706','Figure2g-j')
 summary=[];zero=[];dups=[];tally=0
 for a,(name,start,end,t)in enumerate(LAYOUT):
  for j in range(start,end+1):
   allthree=[]
   for b in range(3):
    cols=[col(t+1+6*b+i)for i in range(5)]
    y=raw(d,cols,j);q=y[:3]
    mu=mean(q);sd=math.sqrt(float(var(q)))
    good=abs(mu-y[3])<F(1,10**6)and abs(sd-float(y[4]))<1e-6
    if not good:
     assert j==15 and b==2 and abs(mean(q[1:])-y[3])<F(1,10**6)and abs(math.sqrt(float(var(q[1:])))-float(y[4]))<1e-6
    tally+=good
    allthree.append(q)
    if j==start:zero.append(tuple(q))
    summary.append([name,b+1,j,cols[0]+':'+cols[-1],*[float(v)for v in y],float(mu),sd,int(good)])
   for i,k in combinations(range(3),2):
    delta=[b-a for a,b in zip(allthree[i],allthree[k])]
    if max(delta)-min(delta)<F(1,10**7):dups.append([name,i+1,k+1,j,*map(float,delta)])
 print('raw',tally,len(summary),len(set(zero)),dups)
 assert tally==89 and len(summary)==90 and len(set(zero))==5
 write('summary_check','condition block row range v1 v2 v3 shown_mean shown_sd recomputed_mean recomputed_sd match',summary)
 write('same_shift','condition block1 block2 row delta_1 delta_2 delta_3',dups)
 v,_=sheet('10706','FigureS4');w,_=sheet('10706','FigureS5a')
 ids=[(col(i)+str(j),col(i+11)+str(j))for i in range(17)for j in range(7,17)]
 matches=[(x,y)for x,y in ids if x in v and v[x]==w.get(y)]
 print('auxiliary',len(matches),sum(x in v for x,y in ids))
 assert all(v.get(x)==w.get(y)for x,y in ids)
 output=[];vectors={};resid=[];controls=[]
 for g in 'bcefg':
  d,f=sheet('14889','Figure 1'+g)
  for cols in ['CDE','FGH','IJK']:
   delta=[]
   for j in range(4,12 if g in 'bc'else 16):
    assert all(c+str(j)not in f for c in cols)
    y=raw(d,cols,j);a,b,c=y
    z=c-(a+b)/2;delta.append(z)
    assert var(y)==(a-b)**2/4+z*z/3 and mean(y)-mean(y[:2])==z/3
    sd2=math.sqrt(float(var(y[:2])));sd3=math.sqrt(float(var(y)))
    output.append([g,cols,j,float(d['B'+str(j)]),float(a),float(b),float(c),float(z),float(z/3),sd2,sd3])
   key=g+cols;vectors[key]=delta
   if g in 'efg':controls.append(delta)
   elif g=='c'or cols=='CDE':resid.append(delta)
   else:assert max(map(abs,delta))<F(1,10**9)
 def compare(V):
  anchors=[F(round(q*1000),1000)for q in V[0]]
  err=max(abs(x-y)for v in V for x,y in zip(v,anchors,strict=True))
  assert err<F(1,10**9)
  return dict(sequence=list(map(float,anchors)),traces=len(V),max_error=float(err))
 features=[compare(resid),compare(controls)]
 print('offsets',features)
 write('column_audit','panel columns row logx first second third delta shift_mean sd_first_two sd_all',output)
 q={}
 for k,u in p.items():
  tag=tuple((x,*a)for x,j,a in u['rows'])
  q.setdefault(tag,[]).append(k)
 identical=[v for v in q.values()if len(v)>1]
 print('identical',identical)
 ix=Counter(v['kind']for v in p.values());print(len(p),ix)
 dump('panels',p)
 dump('relations',dict(auxiliary=len(matches),identical=identical,offset=features,kind=ix,counts=list(Counter(zero).values())))
if __name__=='__main__':audit()
