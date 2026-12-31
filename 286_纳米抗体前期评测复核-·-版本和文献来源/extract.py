"""Optional local recheck. No network requests. See README for inputs."""
from pathlib import Path
import csv,openpyxl,re,hashlib,sys,unicodedata
from collections import Counter,defaultdict
from decimal import Decimal as D
from xml.etree import ElementTree as et
data=Path(sys.argv[1]) if len(sys.argv)>1 else Path("tmp")
out=Path("source")
def read(name):return list(csv.DictReader((out/(name+'.csv')).open(encoding='utf-8-sig')))
def save(s,head,rows):
 with (out/(s+'.csv')).open('w',encoding='utf-8',newline='') as f:
  z=csv.writer(f,lineterminator='\n');z.writerow(head.split());z.writerows(rows)
def checked(p,expected):
 assert hashlib.sha256(p.read_bytes()).hexdigest()==expected,p
 return p
p=data/'acs_61202867.xlsx'
if not p.is_file():p=Path('../nanobody_evidence_20261212/inputs/acs_61202867.xlsx')
w=openpyxl.load_workbook(checked(p,'c81cf4a2f564607b1ee8da243c4dc7a7df5149b27582a5097bf75c3a0eb2864e'),data_only=True,read_only=True)
def col(s,n,a=3,b=120):return [q[0]for q in w['Table S'+str(s)].iter_rows(min_row=a,max_row=b,min_col=n,max_col=n,values_only=True)]
names={i:str(t).strip()for i,t in enumerate(col(8,2),1)}
for s,k in ((10,2),(11,8),(12,8)):
 for h in range(3):assert col(s,k+h)==col(8,2+h)
R={j:dict(zip('actual NBsTem TEMPRO NanoMelt DeepSTABp'.split(),(D(str(v))for v in t)))for j,t in enumerate(zip(col(8,3),col(8,4),col(11,11),col(12,11),col(10,5)),1)}
X={j:t for j,t in names.items()if not re.fullmatch(r'sdab\d+',t)}
assert len(X)==59 and len(R)==118
def oldfile(filename,cols,digest,skip):
 f=data/filename
 if f.is_file():
  raw=f.read_bytes()
  assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==digest
  with f.open(encoding='utf-8-sig') as q:
   z=list(csv.reader(q))[1:]
  return [[t[k] for k in cols] for t in z]
 return [r for n,a in skip for r in list(csv.reader((data/n).open(encoding='utf-8-sig')))[a:]]
H=oldfile('Tm_updating.csv',[0,2,3],'a54446e92d5de50a31c1fcd2d5185eb285617b21',[('h0.csv',0),('h1.csv',0)])
H2=oldfile('Tm131.csv',[0,2,3,5,7],'b6a84f657e86fc1b53eb5f430282e2451a289dbb',[('h2.csv',1)])
assert (len(H),len(H2))==(767,131)
H1=H[514:]
def norm(t):return t.strip().casefold()
def join_old(h):
 prev=defaultdict(list)
 for j,t in enumerate(h,1):prev[norm(t[0])].append((j,t))
 counts=Counter(map(norm,names.values()))
 return {j:prev[norm(n)][0] for j,n in names.items() if len(prev[norm(n)])==1 and counts[norm(n)]==1}
J=join_old(H1); K=join_old(H2)

F=join_old(H)
assert len(J)==47 and len(F)==52 and len(K)==118
assert all((t[0]+514,t[1])==F[j]for j,t in J.items())
assert len(set(X)&J.keys())==47
back={i:j for j,(i,t)in K.items()}
assert len(back)==118
for j,(i,t) in K.items():assert tuple(D(a) for a in t[1:])==tuple(R[j][q] for q in ('actual','NBsTem','DeepSTABp','TEMPRO'))
def flat(t):return ''.join(t.itertext()).strip()
def lines(file,id,hashval):
 t=et.parse(checked(data/(file+'.xml'),hashval)).find('.//table-wrap[@id="'+id+'"]')
 return [[flat(x)for x in row.iter('td')]for row in t.iter('tr')if row.find('td')is not None]
b=lines('B','T1','cefb2063e2b1d01086e88b6a1d1d7e08a5aefe94aebc17d8af8a9558be7d3b86')
c=lines('C','Tab1','4ac8463ff9bbf13cc22a0de2ad416c5bce38b3001eda8d1afc8456c3b9c4b1d8')
e=lines('E','tbl2','579a5086293cf3817a3652537e49eae864db3b1ebdb84ca6f16da4241d94b8ad')
def clean(s):return re.sub('[-_‐‑–]','_',unicodedata.normalize('NFKC',s).strip().casefold())
cases={}
def match(g,o,t,v,unit):
 a=[j for j,n in names.items() if clean(n)==clean(t)]
 if g=='A' and o==13:
  assert a==[] and not any(norm(x[0])==norm(t)for x in H2)
  return
 assert len(a)==1
 j=a[0]
 assert j in X and j not in cases and j in J and D(v)==R[j]['actual']
 cases[j]=(g,o,v,unit)
for x in read('panel'):
 i=int(x['panel_row']);n='S'+x['suffix']
 match('A',i,n,x['mean'],'0.05')
 assert norm(H[i+710][0])==norm(n) and D(H[i+710][1])==D(x['mean']) and H[i+710][2].endswith('10.3389/fimmu.2023.1264179')
for i,(row,z)in enumerate(zip(b[:9],read('table')),1):
 assert row[0]==z['suffix'] and row[3].split(' ± ')==[z['mean'],z['spread']]
 match('B',i,'Nb'+row[0],z['mean'],'0.005')
for i,t in enumerate(c,1):match('C',i,t[0],t[3],'0.05')
for i,t in enumerate(e[:2],1):
 assert t[0].startswith('Clone ')
 match('E',i,t[0][6:],t[1],'0.05')
assert Counter(v[0]for v in cases.values())==dict(A=13,B=9,C=9,E=2)

refs=dict(A='10.3389/fimmu.2023.1264179',B='10.3389/fimmu.2023.1268900',C='10.1007/s00253-015-6594-1',E='10.1016/j.jbc.2022.102804')
def history():
 for j,(i,t) in sorted(F.items()):
  g=cases[j][0]if j in cases else ''
  yield j,i,int(j in J),int(D(t[1])==R[j]['actual']),int(t[2].endswith('/'+refs[g]))if g else ''
save('past','row118 row767 tail_unique same_Tm same_DOI',history())
save('editions','row131 row118 actual NBsTem DeepSTABp TEMPRO catalog_flag article',[(i,back.get(i,''),*t[1:],int(bool(re.fullmatch(r'sdab\d+',t[0]))),cases[back[i]][0]if i in back and back[i] in cases else '')for i,t in enumerate(H2,1)])
save('pairs','row118 article paper_order mean half_unit',[(j,*cases[j])for j in sorted(cases)])
save('scores','row118 group actual NBsTem TEMPRO NanoMelt DeepSTABp',[(j,cases[j][0]if j in cases else 'U'if j in X else 'T',*R[j].values())for j in R])
print('Verified published columns, 118 retained identifiers, 33 primary values. Article A uses a manual transcription checked against all 14 archive entries.')
