"""Local regeneration from immutable public archives. Retain only numerical data."""
from spread import *
import sys
sys.path.insert(0,'../../.research-deps')
from extract import FILES,SHA
def extract_fx(f):
 import openpyxl
 assert sha256(f.read_bytes()).hexdigest()=='f3cbec57335f7ca24ace0a2b54639e10f41bd4289fc37531faeb41c6caf7583f'
 wb=openpyxl.load_workbook(f,read_only=True,data_only=True)
 data=list(wb['Figure 5'].values);headers=data[0];out=[]
 for j,c in enumerate((0,12,18,24,30)):
  n=321 if c==30 else 300
  for h in range(2):
   tag=['control','control'][h]if j==0 else ['single','complex'][h]
   s='P'+str(h+1)if j==0 else ('A'if h==0 else 'B')+str(j)
   for k in range(2):
    a=c+1+2*h+k
    if j:assert ('FXN' in headers[a])==bool(h)
    assert headers[a]==headers[c+1+2*h]
    for t in range(1,n+1):
     x,y=data[t][c],data[t][a]
     assert type(x) in (int,float) and type(y)in(int,float) and x>0
     out.append([s,k+1,tag,t+1,x,y])
 write('source/external','unit rep type excel_row x y',out)
 wb.close()
def link(p,f):
 assert sha256(p.read_bytes()).hexdigest()==SHA[0]
 assert sha256(f.read_bytes()).hexdigest()=='30be533c262acea2575f385c87656dd9b4956abaea1c1a9e7817fe7e926eb059'
 R=rows(p);D=rows(f);assert len(D)==640
 out=[]
 for j,x in enumerate(R,1):
  parts=x['Name'].split(' ',1)
  key=parts[1]if len(parts)==2 and parts[0].isdigit()else x['Name']
  hits=[(i,z['tm'])for i,z in enumerate(D,1)if key==z['name']]
  out.append([j,len(hits),*(hits[0]if len(hits)==1 else ['',''])])
 write('source/keycheck','row matches bench_row tm',out)
 print('Matched by identifier',sum(r[1]==1 for r in out))
if __name__=='__main__':
 root=Path(sys.argv[1])
 extract_fx(root/'FXN.xlsx')
 link(root/FILES[0],root/'dataset_640.csv')
