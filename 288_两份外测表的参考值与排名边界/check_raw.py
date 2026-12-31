"""Optional direct check with all raw statistical archives and the original tables."""
import tables
from pathlib import Path
from decimal import Decimal as D
from audit import read,I,score,models
import sys,statistics as st
if not __debug__:raise RuntimeError('Assertions required')
folder,d=map(Path,sys.argv[1:3])
tables.compare(folder,d)
T,V,M,A,B,Y,P=tables.fetch(d,folder/'paper_results.zip')
r=read('source/ranks')
assert len(r)==83
vals=sorted(set(D(b[2])for b in B.values()))
assert all(x['method']==B[i][3]and int(x['y'])==vals.index(D(B[i][2]))+1 for i,x in enumerate(r,1))
for k in ['baseline',*I,'rest']:
 sy=sorted(set(Y)-set(M)if k=='rest'else set(Y))
 y=[float(T[M[i]][3]if i in I.get(k,[])else Y[i]) for i in sy]
 for p in models:
  x=[float(P[p][i])for i in sy]
  d1=[abs(a-b)for a,b in zip(x,y)]
  direct=[st.correlation(x,y),st.mean(d1),st.mean(v*v for v in d1)**0.5]
  row=next(r for r in read('scores')if r['scope']==k and r['model']==p)
  assert all(abs(s-float(row[m]))<5.01e-10 for s,m in zip(direct,['r','mae','rmse']))
print('Direct computation from 4 archived predictions confirmed all 60 scores. Prior ranking and methods align on 83 rows.')
