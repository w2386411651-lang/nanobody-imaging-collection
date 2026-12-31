"""Compare the files relevant to score provenance over two releases."""
from pathlib import Path
from hashlib import sha256,sha1
import io,zipfile,sys
from common import save
def files(p,h,git):
 b=Path(p).read_bytes()
 assert sha256(b).hexdigest()==h
 assert sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==git
 z=zipfile.ZipFile(io.BytesIO(b))
 m={k.split('/',1)[1]:k for k in z.namelist()if k.endswith(('.csv','.xlsx','.txt'))}
 return z,m
def check(a,b):
 z,u=files(a,'a1426babec589a71b1e7babe6c3c8e46e2eb5942addf642287a643ee19f74f7b','4bc092ebea51cbe90c037214caeb32c77bae210a')
 w,v=files(b,'03eb0fcf989f28dc883523f76eafadf8ac2c77cea97d386f2858f13766b77cbd','1516671676b3c1c628d14ae83843c1d7589c1b85')
 assert not set(u)-set(v) and set(v)-set(u)=={'raw_nrl_data.xlsx','raw_nbthermo_json_data.csv'}
 result=[]
 for key in sorted(v):
  q=w.read(v[key])
  if key in u:assert z.read(u[key])==q
  result.append([key,len(q),int(key in u),sha256(q).hexdigest()])
 save('history','file bytes identical_in_early sha256',result)
 print('Compared',len(u),'shared tabular files byte for byte, two new source files.')
if __name__=='__main__':check(*sys.argv[1:3])
