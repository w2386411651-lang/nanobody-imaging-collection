"""Extract publication, method and split indices. No upstream code."""
from pathlib import Path
from collections import Counter
import csv,json,gzip,sys,re,hashlib
import numpy as np
def check(p,h):
 s=p.read_bytes();assert hashlib.sha256(s).hexdigest()==h,p.name
 return s
def link(directory):
 num=json.loads(gzip.decompress(check(Path('source/numbers.json.gz'),'e58f51bcadfa46733c1c5c7db07cfc12afc076317cd945494880bf872719ed1c')))
 tbl=list(csv.DictReader(check(directory/'dataset_640.csv','30be533c262acea2575f385c87656dd9b4956abaea1c1a9e7817fe7e926eb059').decode('utf-8-sig').splitlines()))
 docs=json.loads(check(directory/'NbThermo_database.json','e13694e66b6cde9983eacbaad4cbfeeecfc9a6f9ce4790f7eb2e00b609caebab'))
 db={r['id']:r for r in docs}
 assert len(db)==548 and len(tbl)==640
 assert [float(r['tm'])for r in tbl]==num['Y']
 rows=[];ambig=0
 for i,r in enumerate(tbl):
  if r['source']!='NbThermo':continue
  ids=[x.split('.')[1]for x in r['id'].split('/')]
  doi={re.search(r'10\.\d{4,9}/\S+',db[j]['Info']['Reference']['DOI'].strip().lower())[0]for j in ids}
  if len(doi)!=1:ambig+=1;continue
  m=r['exp_method']
  assert abs(sum(float(db[j]['Tm'][m]['value'])for j in ids)/len(ids)-num['Y'][i])<1e-6
  rows.append((i+1,doi.pop(),m,len(ids)))
 assert len(rows)==403 and len(set(r[1]for r in rows))==58 and ambig==2
 def save(name,head,rows):
  with open('source/'+name+'.csv','w',encoding='utf-8-sig',newline='')as f:
   w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(rows)
 save('papers','row doi method n_ids',rows)
 G=num['groups'];F=[]
 for seed in (0,42,100):
  out=np.zeros(640,int);p=0
  for k in sorted(set(G)):
   ix=[i for i,g in enumerate(G)if g==k]
   a=np.sort(np.arange(p,p+len(ix))%3);p+=len(ix)
   np.random.RandomState(seed).shuffle(a);out[ix]=a
  F.append(out.tolist())
 assert F==num['F']
 save('strata','row stratum a b c',[(i+1,g,*f)for i,(g,*f)in enumerate(zip(G,*F))])
if __name__=='__main__':link(Path(sys.argv[1]))
