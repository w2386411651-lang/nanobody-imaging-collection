"""Read only archival identifiers, bibliographic fields, technique labels and numerical equivalence."""
from pathlib import Path
from decimal import Decimal
import csv,hashlib,io,json,sys,re
if not __debug__:raise RuntimeError('Assertions required')
D=Path(sys.argv[1])
def load(name,h):
 b=(D/name).read_bytes();assert hashlib.sha256(b).hexdigest()==h,name
 return b.decode('utf-8-sig')
def save(name,h,rows):
 f=io.StringIO();w=csv.writer(f,lineterminator='\n');w.writerow(h.split());w.writerows(rows)
 p=Path('source',name+'.csv');b=f.getvalue().encode('utf-8-sig')
 if '--generate'in sys.argv:p.write_bytes(b)
 else:assert p.read_bytes()==b
def doi(s):
 m=re.search(r'10\.\d{4,9}/\S+',s.strip().lower())
 return m[0]if m else ''
db={r['id']:doi(r['Info']['Reference']['DOI'])for r in json.loads(load('NbThermo_database.json','e13694e66b6cde9983eacbaad4cbfeeecfc9a6f9ce4790f7eb2e00b609caebab'))}
t=list(csv.DictReader(io.StringIO(load('dataset_640.csv','30be533c262acea2575f385c87656dd9b4956abaea1c1a9e7817fe7e926eb059'))))
assert len(t)==640 and len(db)==548
groups={};links=[];rows=[]
for i,r in enumerate(t,1):
 ids=re.findall(r'NbThermo\.([0-9]+)',r['id'])
 assert len(ids)==r['id'].count('NbThermo.')
 for j in ids:
  assert db[j];links.append((i,j,db[j]))
 eq=groups.setdefault(Decimal(r['tm']),i)
 rows.append((i,r['source'],r['exp_method'],eq))
save('records','row label method equal_key',rows)
save('catalog','row accession doi',links)
x=list(csv.reader(io.StringIO(load('NanoMelt_83_external_dataset.csv','d6e74f91dab98beacfe87413c4a194995adda322473b8b67aa137f22e3f9e52f'))))
assert len(x)==87 and x[3][8:10]==['Source for plot','Source']
save('external','row source plot',[(j,doi(r[9]) or r[9],doi(r[8])or r[8])for j,r in enumerate(x[4:],1)])
print('checked records, accession links and external source labels',len(rows),len(links),len(x)-4)
