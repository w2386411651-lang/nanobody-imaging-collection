"""Static numerical extraction and exact-grid comparisons for the secondary analysis.
Archive tokens are treated solely as data. No pickle.load or execution."""
import sys
sys.path.insert(0,'../../.research-deps')
from extract import *
import numpy as np
def blocks(buf):
 num=0
 for op,a,pos in pickletools.genops(buf):
  k=op.name
  if k=='EMPTY_DICT':num+=1;txt=[];B=[];L=[];Q=[];v=[]
  elif k=='SHORT_BINUNICODE':txt.append(a)
  elif k=='BYTEARRAY8':B.append(np.frombuffer(a,dtype='<f8'))
  elif k=='SHORT_BINBYTES':v.append(struct.unpack('<d',a)[0])
  elif k=='NONE'and num in (28,67) and len(B)==2:v.append(np.nan)
  elif k=='EMPTY_LIST':Q=[]
  elif k=='BINFLOAT':Q.append(a)
  elif k=='APPENDS'and len(L)<4:L.append(np.array(Q))
  elif k=='SETITEMS':
   tag=txt[txt.index('label')+1]if num==1 else txt[0]
   assert len(L)==4 and len(v)>=4
   yield num,tag,B,L,v
def extract(p):
 buf=p.read_bytes();assert hashlib.sha256(buf).hexdigest()==SHA[1]
 tags={};out={};lens=[]
 for i,key,B,L,v in blocks(buf):
  if key not in tags:tags[key]=len(tags)+1
  ratio,x,m,n=L
  assert len(ratio)==len(m)==len(n)==len(x)+2
  assert np.all(np.diff(x)>0) and len(B)==10
  assert len(B[0])==len(B[1])==6 and len(B[2])==len(B[3])==3000
  assert len(v)==5
  # retain anonymized numerical traces, separate from the four source files
  out['q'+str(i)]=np.array([tags[key],*B[0],*v])
  out['x'+str(i)]=x;out['y'+str(i)]=ratio
  out['fit'+str(i)]=np.array(B[2:4])
  for h,j in [('b',4),('a',7)]:
   out[h+str(i)]=B[j]
   out[h+'fit'+str(i)]=np.array(B[j+1:j+3])
 assert len(tags)==47 and i==94
 np.savez_compressed('source/traces.npz',**out)
 print(hashlib.sha256(Path('source/traces.npz').read_bytes()).hexdigest())
if __name__=='__main__':extract(Path(sys.argv[1]))
