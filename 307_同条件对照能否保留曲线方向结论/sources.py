"""Read the two workbooks as exact decimals, retaining all wells and addresses."""
from read_cftr import F,load,dump,E,Path,ZipFile,sha256
from shift import curve
from collections import namedtuple
import json
P2=Path('source/42003_2025_9166_MOESM3_ESM.xlsx')
def col(i):
 return (col((i-1)//26)if i>26 else '')+chr((i-1)%26+65)
def other():
 assert sha256(P2.read_bytes()).hexdigest()=='e8679e5d308d90dc4cf7b0b879d2de06f8bcb79fd1a7117668a7f8b65484436b'
 with ZipFile(P2)as z:
  head,=[s for s in E.fromstring(z.read('xl/workbook.xml')).findall('.//{*}sheet')if s.get('name')=='Figure S11']
  rid=next(v for k,v in head.items()if k.endswith('}id'))
  path,=[s.get('Target')for s in E.fromstring(z.read('xl/_rels/workbook.xml.rels'))if s.get('Id')==rid]
  xml=E.fromstring(z.read(path.lstrip('/')if path.startswith('/')else 'xl/'+path))
  ss=[''.join(v.text or ''for v in item.findall('.//{*}t'))for item in E.fromstring(z.read('xl/sharedStrings.xml'))]
  d={}
  for c in xml.findall('.//{*}c'):
   id=c.get('r');v=c.findtext('{*}v')
   if v is None:continue
   if int(''.join(q for q in id if q.isdigit()))>25:continue
   assert c.find('{*}f')is None,id
   d[id]=ss[int(v)]if c.get('t')=='s'else F(v)
 vals={};meta={}
 for label,top,n in [('X',3,3),('Y',17,4)]:
  assert d['A'+str(top-1)]==('HALO-CXCR4'if label=='X'else 'SNAP-ACKR3')
  for j in range(n):
   idx=2+12*j
   assert d[col(idx)+str(top-1)]=='Exp '+str(j+1)
   for off,name in [(0,'400'),(6,'700')]:
    for k,side in enumerate('BC'):
     tag=label+'_'+name+'_'+str(j+1)+'_'+side
     a=idx+off+3*k
     cols=[col(p)for p in range(a,a+3)]
     caption=d[cols[0]+str(top)]
     assert caption=='VUN'+name+(' + GD 301'if k else '')
     vals[tag]=[[str(d['A'+str(i)]),i,[str(d[c+str(i)])for c in cols]]for i in range(top+1,top+9)]
     meta[tag]=['Figure S11',['A']+cols,top,caption,d['A'+str(top-1)]]
 assert len(vals)==28
 return vals,meta
def raw():
 v,m=load()
 v1,m1=other()
 return ({k:t for k,t in v.items()if k.startswith('A_')}|v1,{k:[b[0],list(b[1]),*b[2:]]for k,b in m.items() if k.startswith('A_')}|m1)
def tocurve(rows):
 a=curve([[x,i,[min(map(F,y)),max(map(F,y))]]for x,i,y in rows])
 assert len(a.x)>=6 and a.x[0]==0 and a.x[-1]>=2*a.x[1]
 return a._replace(row=[sum(map(F,rows[0][2]))/len(rows[0][2])])
def info():
 v,m=raw()
 curves={k:tocurve(t)for k,t in v.items()}
 groups=sorted({k.rsplit('_',2)[0]for k in curves})
 panels={g:[(curves[g+'_'+str(j)+'_B'],curves[g+'_'+str(j)+'_C'])for j in range(1,5 if g.startswith('Y')else 4)]for g in groups}
 assert len(curves)==64 and all(a.x==b.x for p in panels.values()for a,b in p)
 return panels
if __name__=='__main__':
 assert __debug__
 v,m=raw();dump('source/values.json',v);dump('source/coordinates.json',m)
 print(list(info()))
 for q in 'AXY':
  print(q,sum(len(y)for k,rows in v.items()if k.startswith(q)for x,i,y in rows))
