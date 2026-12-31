"""Numerical extraction from a fixed archived file; no unpickling or execution."""
from pathlib import Path
import numpy as np
import pickletools,hashlib,sys
HASH='c129be7c24ffe46188835d45e569bb01cfc3edc3c1390dddc86f9990a3150bb6'
def data(p):
 buf=p.read_bytes()
 assert hashlib.sha256(buf).hexdigest()==HASH
 groups={};out={};n=0
 for op,val,_ in pickletools.genops(buf):
  k=op.name
  if k=='EMPTY_DICT':txt=[];B=[];L=[];n+=1
  elif k=='SHORT_BINUNICODE':txt.append(val)
  elif k=='BYTEARRAY8':B.append(np.frombuffer(val,dtype='<f8'))
  elif k=='EMPTY_LIST':Q=[]
  elif k=='BINFLOAT':Q.append(val)
  elif k=='APPENDS'and len(L)<4:L.append(np.array(Q))
  elif k=='SETITEMS':
   name=txt[txt.index('label')+1]if n==1 else txt[0]
   g=groups.setdefault(name,len(groups)+1)
   if n==1:assert txt.index('ratio_fluo_trace')<txt.index('350_fluo_trace')<txt.index('330_fluo_trace')
   r,a,y,x=L
   assert len(r)==len(x)==len(y)==len(a)+2 and len(B)==10 and min(map(min,(x,y,r)))>0
   T=np.linspace(22.,95.,len(r))
   assert max(abs(a-T[1:-1]))<1e-10
   def window(k):
    b=B[k];s=(b[-1]-b[0])/202
    z=(np.array([b[0]+s,b[-1]-s])-T[0])/(T[1]-T[0])
    assert max(abs(z-z.round()))<1e-7
    return z.round().astype(int)
   l,h=window(8);i,j=window(5)
   assert 0<=max(i,l)<min(j,h)<len(T)
   out['r'+str(n)]=np.vstack([T,x,y,r])
   out['m'+str(n)]=np.array([g,l,h,i,j])
 assert n==94 and len(groups)==47
 np.savez_compressed('source/numeric.npz',**out)
 print(hashlib.sha256(Path('source/numeric.npz').read_bytes()).hexdigest())
if __name__=='__main__':data(Path(sys.argv[1]))
