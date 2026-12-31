from model import *
from hashlib import sha256
def gather():
 rows=[]
 for i in range(1,95):
  c=Case(i)
  for j,h,T,value in sparse[i-1]['points']:
   assert c.x[h]==T and c.y[(j-1)%3,h]==value
  rows.append(dict(id=i,group=c.g,n=c.n,tol=c.d,H0=c.h,edge=int(refs[i-1]['edge']),sel=c.sel.tolist(),nine=c.nine.tolist(),X=c.x.tolist(),A=c.y[0].tolist(),B=c.y[1].tolist()))
 return rows
if __name__=='__main__':
 raw=json.dumps(gather(),separators=(',',':'),allow_nan=False).encode()
 path=Path('source/observations.json')
 if path.exists():assert path.read_bytes()==raw
 else:path.write_bytes(raw)
 print(len(raw),sha256(raw).hexdigest())
