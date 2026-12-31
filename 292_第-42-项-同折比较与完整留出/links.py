"""Recover DOI membership only, without using measured or predicted values."""
from common import *
import json,re,sys
base=Path(sys.argv[1])
def checked(f,s):
 b=(base/f).read_bytes()
 assert hashlib.sha256(b).hexdigest()==s
 return b.decode('utf-8-sig')
records=csv.DictReader(checked('dataset_640.csv','30be533c262acea2575f385c87656dd9b4956abaea1c1a9e7817fe7e926eb059').splitlines())
db=json.loads(checked('NbThermo_database.json','e13694e66b6cde9983eacbaad4cbfeeecfc9a6f9ce4790f7eb2e00b609caebab'))
M={x["id"]:x["Info"]["Reference"]["DOI"]for x in db}
mapped={int(x['row']):x['doi'] for x in read('source/papers')}
extra=[]
source=Counter()
for i,r in enumerate(records,1):
 source[r['source']]+=1
 if r['source']!='NbThermo':continue
 docs=sorted({re.search(r'10\.\d{4,9}/\S+',M[s.split('.')[1]].strip().lower())[0] for s in r['id'].split('/')})
 if len(docs)==1:assert mapped[i]==docs[0]
 else:
  for d in docs:extra.append((i,d))
  print(i,docs,[[u for u,x in mapped.items()if x==d]for d in docs])
assert len({i for i,d in extra})==2
print(source)
save('source/multiple','row doi',extra)
