"""Exact cell extraction from the three Sigoillot et al. ELISA sheets, without Excel."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json
from zipfile import ZipFile
from xml.etree import ElementTree as E
from string import ascii_uppercase as A
P=Path('source/41467_2019_10714_MOESM4_ESM.xlsx')
def dump(path,v):Path(path).write_bytes((json.dumps(v,indent=1)+'\n').encode())
def load():
 assert sha256(P.read_bytes()).hexdigest()=='3177712db4b81a00a8c1f059ad65bacc52eed569b8fa93c906f5e75f2bce4dfd'
 vals={};maps={}
 with ZipFile(P)as z:
  names=[c.get('name')for c in E.fromstring(z.read('xl/workbook.xml')).findall('.//{*}sheet')]
  st=[''.join(t.text or ''for t in a.findall('.//{*}t'))for a in E.fromstring(z.read('xl/sharedStrings.xml'))]
  for idx,heads,tag,title in [(1,[4,17,30,43,56,70],'A','Figure1 a,b,c,d,e'),(11,[4,17,30],'S','Suppl Figure4bcd'),(4,[3,16],'F','Figure 4a,b')]:
   assert names[idx-1]==title
   d={}
   for cell in E.fromstring(z.read('xl/worksheets/sheet%d.xml'%idx)).findall('.//{*}c'):
    addr=cell.get('r');v=cell.findtext('{*}v')
    assert cell.find('{*}f') is None and addr not in d
    if v is not None:d[addr]=st[int(v)]if cell.get('t')=='s'else F(v)
   for j,h in enumerate(heads):
    for b in range(3):
     for q in range(1 if idx==4 else 2):
      if idx==4:
       cols='A'+A[1+b*2:3+b*2];key='F'+('ab'[j])+'_'+d[cols[1]+str(h)]
      else:
       c=5*b;cols=A[c]+A[c+1+2*q:c+3+2*q]
       name=(['D12','T2a','T27','T4','T8','G3a']if idx==1 else ['T2a','D12','T27'])[j]
       assert name in d[cols[0]+str(h)]
       key=f"{tag}_{name}_{b+1}_{'BC'[q]}"
      rr=[]
      for i in range(h+1,h+11):
       a=[d.get(c+str(i))for c in cols]
       if not any(t is not None for t in a):break
       assert all(type(t)is F for t in a)
       rr.append([str(a[0]),i,list(map(str,a[1:]))])
      xs=[F(t[0])for t in rr]
      assert len(rr)>=6 and xs==sorted(set(xs)) and xs[0]==0
      assert key not in vals
      vals[key]=rr;maps[key]=[title,cols,h,d[cols[1]+str(h)],d.get(cols[1]+str(h-1))]
 assert len(vals)==60
 return vals,maps
def overlaps(data):
 out={}
 for k,v in data.items():
  if not k.startswith('S_'):continue
  hits=[]
  for name,r in data.items():
   if not name.startswith('A_'):continue
   def read(d):return set((x,*y)for x,i,y in d)
   def short(d):return set(tuple(sorted(y))for x,i,y in d)
   n=len(read(r)&read(v));m=len(short(r)&short(v))
   if n or m>1:hits.append((name,n,m,len(v),len(r)))
  out[k]=hits
 return out
if __name__=='__main__':
 assert __debug__
 data,meta=load();dup=overlaps(data)
 for k in ('A','S','F'):
  print(k,sum(t.startswith(k)for t in data),sum(len(v)for t,v in data.items()if t.startswith(k)))
 print(dup)
 dump('source/cftr.json',data);dump('source/cells.json',meta);dump('reuse.json',dup)
