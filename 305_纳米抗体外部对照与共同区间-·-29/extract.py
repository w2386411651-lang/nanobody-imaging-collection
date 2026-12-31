"""Extract selected aggregate comparison panels from original source spreadsheets."""
import json,csv,itertools
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from hashlib import sha256
from string import ascii_uppercase as AZ
def dump(n,obj):Path(n).write_bytes((json.dumps(obj,ensure_ascii=False,indent=1)+'\n').encode())
HASH={'48536':'5c1a86bd587fc0248a08a0bd2e1688d552cb7e633e5d29530f5286586281addc',
'49000':'5bb346afa007ba5924f4eb3303255e5e7f431fd5088d8b58aa2ca29cde3ef2d3',
'52947':'17ab0bc2e9cf300b96bfed899819889ef25bd03420b60cca3547f3e6fd1a8666',
'72093':'84a001539205958380acb303de6560e4cf895afa395e9ab8a7ef4e7e0f9523df'}
def sheet(key,title):
 token=key,title
 if token in cache:return cache[token]
 p=next(Path('source').glob('*_'+key+'_*xlsx'))
 assert sha256(p.read_bytes()).hexdigest()==HASH[key]
 with ZipFile(p)as z:
  rel=next(x for x in ET.fromstring(z.read('xl/workbook.xml')).findall('.//{*}sheet')if x.get('name')==title)
  paths={x.get('Id'):x.get('Target')for x in ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
  tar=paths[rel.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id')]
  s=ET.fromstring(z.read(tar[1:]if tar.startswith('/')else 'xl/'+tar))
  ss=None;d={}
  for e in s.findall('.//{*}c'):
   addr=e.get('r');w=e.findtext('{*}v')
   if not w:continue
   if e.get('t')=='s':
    if ss is None:ss=[''.join(v.text or ''for v in t.findall('.//{*}t')) for t in ET.fromstring(z.read('xl/sharedStrings.xml'))]
    d[addr]=ss[int(w)].strip()
   elif e.get('t')in(None,'n'):d[addr]=F(w)
   else:d[addr]=w
 cache[token]=d
 return d
cache={};series={};jobs=[]
def curve(key,tab,id,col,start,end,ys,sign=1,log=False,restore=False):
 assert id not in series
 d=sheet(key,tab);points=[]
 for j in range(start,end+1):
  x=d.get(col+str(j));a={}
  if x is None:continue
  assert type(x)is F
  if log:assert x.denominator==1 and x<=0
  if log and x:x=F(10)**int(x)
  for c in ys:
   y=d.get(c+str(j))
   if y is None or y=='N/A':continue
   if type(y)==str and y.endswith('*'):
    assert (tab,c,j)in [('Sup Figure 5H','D',4),('Fig 1e','E',9)]
    if not restore:continue
    y=F(y[:-1])
   assert type(y)is F,(tab,id,c,j,y)
   a[c]=str(sign*y)
  if a:points.append([str(x),j,a])
 points.sort(key=lambda p:F(p[0]))
 xs=[F(x)for x,j,a in points]
 assert xs==sorted(set(xs))and min(xs)>=0 and len([v for v in xs if v])>=5,(id,xs)
 assert xs[-1]>=2*next(v for v in xs if v)
 series[id]=dict(source=key,sheet=tab,xcol=col,ys=ys,sign=sign,log=log,restore=restore,points=points)
 return id
def pair(group,a,b,mode='raw'):
 jobs.append(dict(id=f'{group}_{a}_{b}'+('' if mode=='raw'else '_'+mode),group=group,a=a,b=b,mode=mode))
def allpairs(group,ids):
 for a,b in itertools.combinations(ids,2):pair(group,a,b)
def main():
 assert __debug__
 u=[curve('52947','Fig 1b','U'+str(i),'A',4,9,cols)for i,cols in enumerate(['BCD','EFG','HIJ','KLM','NOP'])]
 for v in u[:4]:pair('target',u[4],v)
 allpairs('background',u[:4])
 for n,m in enumerate('ABCDeFGH'):
  t='Sup Figure 5'+m;i=2 if m not in 'CD' else 3
  for flag in ([False,True]if m=='H'else [False]):
   k='M'+m.upper()+('x'if flag else '')
   ids=[curve('72093',t,k+label,'A',i,i+(5 if n<4 else 11),cols,restore=flag)for label,cols in zip('TV',['BC','DE'])]
   pair('flag'if flag else 'blank'if m in 'DH'else 'vector',*ids)
 for job in list(jobs):
  if job['group']=='flag':continue
  x,y=job['a'],job['b']
  pair('means',x,y,'mean')
 for v,p in list(series.items()):
  if p['restore']:continue
  for a,b in itertools.combinations(p['ys'],2):pair('repeat',v,v,a+b)
 for flag in [False,True]:
  p=curve('52947','Fig 1e','UA'+('x'if flag else ''),'A',4,9,'BCDE',restore=flag)
  if not flag:q=curve('52947','Fig 1e','UB','A',4,9,'FG')
  pair('flag'if flag else 'function',p,q)
 for j,ix in enumerate('cde'):
  ids=[curve('72093','Figure 4'+ix,'F'+ix+str(n),'A',4,13,u)for n,u in enumerate(['BCD','EFG']if j==0 else ['BC','DE'])]
  pair('ctrl4',*ids)
 for t,ix,x,rng,cols in [('Sup Figure 4c','s','B',(4,13),('CD','EF')),('Figure 5e','v','A',(3,12),('BC','DE'))]:
  pair('ctrl4' if ix=='s'else 'other5',*[curve('72093',t,'F'+ix+str(n),x,*rng,u)for n,u in enumerate(cols)])
 for panel,cols,sign in [('4','ADGJ',1),('5','BFJNR',-1),('6','AE',-1)]:
  allpairs('current'+panel,[curve('48536','Fig'+panel+'A','T'+panel+str(n),v,4,17,AZ[AZ.index(v)+1],sign)for n,v in enumerate(cols)])
 def arr(tab,k,r,cols):
  return [curve('49000',tab,k+str(n),'B',r,r+(7 if k=='P'else 8),c,1 if k=='P'else -1,True)for n,c in enumerate(cols)]
 pos=arr('Figure1d','P',5,'CFILOR')
 allpairs('positive',pos)
 for a,b in itertools.combinations(pos,2):pair('nozero',a,b,'nozero')
 allpairs('competition1',arr('Figure1c','A1c',5,'IL'))
 allpairs('competition1',[arr('Figure1e','A1e'+str(i),5+13*i,'F')[0]for i in (0,1)])
 for panel in ['2e','3b']:allpairs('competition23',arr('Figure'+panel,'A'+panel,5,'FILO'))
 for i in range(3):allpairs('competition4',arr('SuppFigure4','S4'+str(i),5+12*i,'FILOR'))
 s={i:arr('SuppFigure6','S6'+chr(65+i),5+12*i,'F')[0]for i in range(11)if i!=1}
 other=s.pop(6)
 allpairs('condition6',list(s.values()))
 for v in s.values():pair('extra6',v,other)
 for v in 'cd':
  allpairs('condition10',[arr('SuppFigure10'+v,'S10'+v+str(i),6+i*13,'F')[0]for i in range(3)])
 dup={};seen={}
 with open('locations.csv','w',newline='',encoding='utf-8-sig')as f:
  w=csv.writer(f);w.writerow('id source sheet x_column y_columns sign x_log10_except_zero restored_flag positions observations identical_to'.split())
  for id,p in series.items():
   key=tuple((x,tuple(a.values()))for x,j,a in p['points'])
   if key in seen:dup[id]=seen[key]
   else:seen[key]=id
   w.writerow([id,*[p[k]for k in 'source sheet xcol ys sign log restore'.split()],len(key),sum(len(a)for x,a in key),dup.get(id,'')])
 print('series jobs identical',len(series),len(jobs),dup)
 assert len(set(j['id']for j in jobs))==len(jobs)
 dump('panels.json',dict(series=series,jobs=jobs,identical=dup))
if __name__=='__main__':main()
