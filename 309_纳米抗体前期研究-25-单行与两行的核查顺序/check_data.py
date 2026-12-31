"""An independent extraction by openpyxl/Decimal. Cross-check response duplicates within the main and supplement."""
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
from openpyxl import load_workbook
from openpyxl.worksheet import _reader
from paths import read,dump
import hashlib
def run():
 assert __debug__
 old=_reader._cast_number
 from_excel=_reader.from_excel
 _reader.from_excel=lambda v,*args,**kw:from_excel(float(v),*args,**kw)
 _reader._cast_number=Decimal
 try:
  wb=load_workbook('source/41467_2019_10714_MOESM4_ESM.xlsx',data_only=False)
  tab=load_workbook('source/B09_CompareResultsRawData.xlsx',data_only=False,read_only=True)['Export']
  ext={c.coordinate:c for row in tab.iter_rows(max_row=60,max_col=2) for c in row if c.value is not None}
 finally:
  _reader._cast_number=old
  _reader.from_excel=from_excel
 data=read('source/cftr');lookup=read('source/cells');results={}
 def check(key,s,cols,I):
  rr=[]
  for i in I:
   x,*q=[s[c+str(i)].value for c in cols]
   if x is None:assert all(a is None for a in q);continue
   rr.append([str(F(x)),i,[str(F(t))for t in q]])
  assert rr==data[key] and lookup[key][:2]==[s.title,cols]
  results[key]=tuple((x,*sorted(q))for x,i,q in rr)
 for letter,info,w in [('A',[('D12',5),('T2a',18),('T27',31),('T4',44),('T8',57),('G3a',71)],'Figure1 a,b,c,d,e'),
          ('S',[('T2a',5),('D12',18),('T27',31)],'Suppl Figure4bcd')]:
  for label,i in info:
   for j,(left,right)in enumerate([('ABC','ADE'),('FGH','FIJ'),('KLM','KNO')],1):
    for cls,cols in zip('BC',(left,right)):
     check(f'{letter}_{label}_{j}_{cls}',wb[w],cols,range(i,i+10))
 for letter,i in [('Fa',4),('Fb',17)]:
  for q,cols in zip(('T2a','T8','G3a'),('ABC','ADE','AFG')):
   check(letter+'_'+q,wb['Figure 4a,b'],cols,range(i,i+8))
 assert results.keys()==data.keys() and len(results)==60
 primary={q:v for q,v in results.items()if q.startswith('A_')}
 dup={q:next(k for k,v in primary.items()if v==r)for q,r in results.items()if q.startswith('S_')and q.endswith('_B')}
 assert len(dup)==9 and len(set(results.values()))==51
 assert sum(len(results[q])for q in dup)==85
 assert [[str(F(ext['A'+str(i)].value)),i,[str(F(ext['B'+str(i)].value))]]for i in range(45,61)]==read('source/repo')['MST_B09']
 assert F(ext['B37'].value)==F('929.479610268114')
 assert hashlib.sha256(Path('source/earlier.json').read_bytes()).hexdigest()=='64269dd8be16550aef829709b221b6c20e1bc99a2ec594399d0c0b2e478486e5'
 out=dict(duplicate_series=dup,listed=len(results),distinct=len(set(results.values())),positions=sum(map(len,set(results.values()))),B09=16)
 dump('source_audit.json',out);print(out)
if __name__=='__main__':run()
