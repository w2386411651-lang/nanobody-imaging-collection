"""Recheck the reported gain, the overlap with the archive, and the temperature-tie exception."""
from check_plans import *
import json,gzip
from decimal import Decimal
def compare():
 f=decode('source/strata','abc')
 D=[f,decode('folds',['new1','new2','new3']),decode('protected','abc'),decode('relaxed','abc')]
 data=json.loads(gzip.decompress(Path('source/numbers.json.gz').read_bytes()),parse_float=Decimal)
 assert list(map(list,zip(*f)))==data['F']
 z=rows('paper_summary')
 w=defaultdict(list)
 for r in rows('source/papers'):w[r['doi'],r['method']].append(int(r['row'])-1)
 key=[a for a in w.values()if len(a)>1]
 assert len(key)==47
 assert set(key[42])=={565,566,567,568}
 seen=rows('different')
 for t,k in enumerate(('original','blind','protected','relaxed')):
  a=D[t]
  changed=Counter((int(meets(f,i,j)>0),int(meets(a,i,j)>0))for i,j in combinations(range(640),2))
  print(k,dict(changed))
  if k=='blind':assert changed=={(1,1):111839,(1,0):31944,(0,1):47130,(0,0):13567}
  y=data['Y']
  m=[]
  for i,g in enumerate(key):
   pairs=[(h,l)for h,l in combinations(g,2)if y[h]!=y[l]]
   u=sum(meets(a,h,l)>0 for h,l in pairs)
   assert len(pairs)==int(seen[i]['pairs']) and u==int(seen[i][k])
   if pairs:m.append(Q(u,len(pairs)))
  assert len(m)==46
  if k=='relaxed':assert min(m)==Q(2,5)
  print('different total',sum(int(l['pairs'])for l in seen),'observed',sum(int(l[k])for l in seen))
if __name__=='__main__':compare()
