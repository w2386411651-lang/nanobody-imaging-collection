"""Re-extract only the decimal measurement areas defined in the analysis plan.
Offline research tables are already present in source/. This script is optional.
"""
import csv,itertools,sys
from pathlib import Path
from fractions import Fraction as F
from xml.etree import ElementTree as ET
from functools import lru_cache
from zipfile import ZipFile
from hashlib import sha256
from string import ascii_uppercase as ABC

books={
'H':('42003_2025_9222_MOESM4_ESM.xlsx','02092757db72a3c26788534fc3e706d694983eb2503f3dd4ce3fe1dfc1a74ce4'),
'K':('41467_2026_80055_MOESM4_ESM.xlsx','b70abfab54e961ba0c7d7afad2c88ccd5d3e7d860d29eb09f8328f0e8cf1c420'),
'L':('42003_2026_10706_MOESM3_ESM.xlsx','8cfa67f4c8bf3e0b0e3e02b5fb5c18934d07329c5e80b7e3fab87692c15290de'),
'B':('41467_2024_51857_MOESM15_ESM.xlsx','546b21fbc008bb94b80c09ed3e48c0daf4b72d293fc162c9f247562bc33c8d07'),
'D':('DalMaso_et_al_Fig1A.xlsx','70841e81aa4fe371c18f3735ebd155ac0a34500898406dabd44ee4a1dd133b05')}
def write(name,header,rows):
 with open('source/'+name+'.csv','w',encoding='utf-8',newline='')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(header.split());w.writerows(rows)
def col(n):return (''if n<26 else 'A')+ABC[n%26]
@lru_cache(None)
def sheet(k,tab):
 file,h=books[k];root=Path(sys.argv[1])if len(sys.argv)>1 else Path('inputs')
 p=root/file
 if not p.exists() and len(sys.argv)==1:
  p=(Path('tmp')if k in 'BD'else Path('../nanobody_summaries_20261228/source'))/file
 assert sha256(p.read_bytes()).hexdigest()==h
 with ZipFile(p)as z:
  rel={i.get('Id'):i.get('Target')for i in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
  sh=next(x for x in ET.fromstring(z.read('xl/workbook.xml')).findall('.//{*}sheet')if x.get('name')==tab)
  target=rel[sh.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id')]
  tree=ET.fromstring(z.read(target[1:]if target.startswith('/')else 'xl/'+target))
  return {c.get('r'):c.findtext('{*}v') for c in tree.findall('.//{*}c')if c.get('t')in(None,'n')and c.findtext('{*}v')is not None}
def run():
 raw=[];pub=[];pairs=[];lookup={};locations=[]
 def add(code,p,tab,refs,flag=''):
  d=sheet(p[0],tab);y=tuple(d[j]for j in refs)
  assert code not in lookup and all(len(j)>0 for j in y)
  lookup[code]=flag
  if len(y)==3:raw.append([code,*y])
  else:assert len(y)==2;pub.append([code,*y])
  locations.append((code,p,tab,' '.join(refs),flag))
 def make(p,position,g):
  for a,b in itertools.combinations(g,2):
   flags=sorted(set(filter(None,[lookup[a],lookup[b]])))
   pairs.append((p+'-'+str(len(pairs)+1).zfill(4),p,position,a,b,' '.join(flags)))
 def by_axis(p,tab,blocks):
  groups={}
  for n,(cx,cols,j0,j1) in enumerate(blocks,1):
   d=sheet(p[0],tab)
   for j in range(j0,j1+1):
    refs=[c+str(j) for c in cols]
    if all(r not in d for r in refs):continue
    x=F(d[cx+str(j)])
    code=f'{p}_{n:02d}_{j:02d}';flag=''
    if p.startswith('L'):
     if not x:flag='base'
     if p=='L3'and j==15 and n==1:flag='reported_two'
    add(code,p,tab,refs,flag)
    groups.setdefault(x,[]).append(code)
  print(p,len(groups),[len(g)for g in groups.values()])
  for i,x in enumerate(sorted(groups),1):make(p,i,groups[x])
 for k in '23':
  by_axis('H'+k,'Fig 2D PV'+k+' ELISA',[('A',[col(1+3*a+x)for x in range(3)],2,12)for a in range(10)])
 by_axis('H3D','Fig 3D',[(x,c,2,12)for x,c in [('A','BCD'),('A','EFG'),('L','MNO'),('Q','RST')]])
 for k in 'CDE':
  by_axis('K4'+k,'Figure 4'+k,[('A',c,6,16)for c in ('BCD','EFG')])
 by_axis('K2C','Figure 2C',[('A',c,5,15)for c in ('BCD','EFG','HIJ')])
 for b in range(3):
  by_axis('L'+str(b+1),'Figure2g-j',[(col(t),[col(t+1+6*b+i)for i in range(3)],j,k)for j,k,t in [(8,15,5),(20,26,5),(31,37,6)]])
 for sub,count,n in [('c',8,2),('e',3,3),('f',3,3)]:
  p='B1'+sub;groups=[]
  for i in range(count):
   series=[]
   for j in range(n):
    c=col(3+n*i+j);code=f'{p}_{i+1}_{j+1}'
    flag='date'if sub=='e'and c=='F'else 'first'if i==0 else ''
    add(code,p,'Figure 1'+sub,[c+str(x)for x in (5,6,7)],flag)
    series.append(code)
   groups.append(series)
  for j,g in enumerate(zip(*groups),1):make(p,j,g)
  for i,g in enumerate(groups,1):make(p+'X',i,g)
 for c,s in zip('CDEF','IJKL'):
  p='D'+c;ids=[]
  for r in range(18,38):
   code=f'{p}_{r:02d}'
   add(code,p,'Feuil1',[c+str(r),s+str(r)])
   ids.append(code)
  make(p,1,ids)
 print('triples, published summaries, pairs:',len(raw),len(pub),len(pairs))
 write('triplets','id y1 y2 y3',raw);write('published','id mean sd',pub)
 write('groups','id panel sheet cells flag',locations)
 write('comparisons','pair panel index a b flag',pairs)
if __name__=='__main__':run()
