"""Check the T27 block in the original Excel file using a second reader and a numerical LP."""
from pathlib import Path
import sys
sys.path.insert(0,'../../.research-deps')
from openpyxl import load_workbook
from scipy.optimize import linprog
import numpy as np
from itertools import combinations
from fractions import Fraction as F
from cohort import dump,get
def main():
 src=get('cohort')['series'];ts=get('triples');e=get('exponent')
 book=load_workbook(next(Path('source').glob('*_10714_*.xlsx')),data_only=True)
 tab=book.worksheets[0];assert tab.title=='Figure1 a,b,c,d,e'
 rows=[]
 for k,j in enumerate([1,6,11],1):
  assert tab.cell(30,j).value=='[T27] M'and tab.cell(30,j+1).value=='Biot-2PT-NBD1'
  z=np.array([[tab.cell(i,j+m).value for m in range(3)]for i in range(31,40+(k!=2))],float)
  if k==2:assert all(tab.cell(40,j+m).value is None for m in range(3))
  raw=src['T27'+str(k)+'B']
  assert np.allclose(z,[[float(F(v))for v in [x,*yy]]for x,_,yy in raw],rtol=2.e-15,atol=0)
  y=z[:,1:];b=y[0].mean();q=np.ptp(y)*.21
  rows.append((1e9*z[1:,0],y[1:].min(axis=1)-b-q,y[1:].max(axis=1)-b+q))
 def lp(ids,h,sign):
  r=[];c=[];I=np.eye(len(ids)+1)
  for j,k in enumerate(ids):
   x,l,u=rows[k]
   for g,a,b in zip(x**(-h),l,u):
    r.extend([a*g*I[-1]-I[j],I[j]-b*g*I[-1]]);c.extend([-a,b])
   for m in range(len(ids)):
    if m!=j:r.append(I[j]-2*I[m]);c.append(0.)
  out=linprog(sign*I[-1],r,c,bounds=(1e-10,None),method='highs-ds',options={'primal_feasibility_tolerance':1.e-10,'dual_feasibility_tolerance':1.e-10})
  assert out.status in (0,2)
  if out.status==0:return float(out.x[-1]**(1/h))
 dif=0
 for ij,vals in zip(combinations(range(3),2),ts['K'].values()):
  dif=max(dif,*[abs(lp(ij,2.,sign)-v*1e9)for sign,v in zip((1,-1),vals)])
 assert dif<1e-10
 h0=float(F(e['threshold'][0]));z=list(range(3))
 checks=[bool(lp(z,h,1))for h in [1,h0-1.e-6,h0+1.e-6,2]]
 assert checks==[True,True,False,False]
 dump('source_check.json',dict(rows=sum(len(v[0])+1 for v in rows),end_error_nM=dif,checks=checks))
 print('raw and alternate fit',dif,checks)
if __name__=='__main__':main()
