"""Independent openpyxl + Decimal readback of all flow-cytometry series."""
import json
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
import openpyxl as op
from openpyxl.worksheet import _reader
SRC=Path(__file__).resolve().parent/'source'
def confirm(test):
    if not test:
        raise ValueError('independent readback failed')
def check(book,data,ref):
    q=json.loads((SRC/(data+'.json')).read_bytes())
    confirm(set(q)=={r[0]for r in ref})
    count=0
    for key,ws,col,yr,rng in ref:
        tab=book[ws]
        observed=[]
        for i in rng:
            h=F(tab[col+str(i)].value)
            x=F(10)**(int(h)+9)if data.startswith('journal')else h
            observed.append([str(x),i,[str(F(tab[c+str(i)].value))for c in yr]])
        confirm(sorted(observed,key=lambda v:F(v[0]))==q[key])
        count+=len(observed)*3
    return count
def main():
    old=_reader._cast_number
    try:
        _reader._cast_number=Decimal
        book=op.load_workbook(SRC/'41467_2026_68339_MOESM4_ESM.xlsx',data_only=False,read_only=False)
        raw=check(book,'journal',[(k,'figure 1','G',c,range(10,17))for k,c in zip(('J_mGlyR','J_CTRL'),('HIJ','KLM'))])
        normalized=check(book,'journal_normalized',[(k,'figure 1','Q',c,range(11,18))for k,c in zip(('J_mGlyR','J_CTRL'),('RST','UVW'))])
        book=op.load_workbook(SRC/'41467_2026_70640_MOESM4_ESM.xlsx',data_only=False,read_only=False)
        f,h='Extend data Fig. 1f','Extend data Fig. 1h'
        shared=check(book,'shen',[('S_4C10rFc',f,'B','CDE',range(6,13)),
                  ('S_4C10mFc',f,'B','FGH',range(6,13)),('S_5E9mFc',f,'K','LMN',range(6,13)),
                  ('S_4C10Bi',h,'B','CDE',range(7,15))])
        print('Independent readback OK',op.__version__,raw,normalized,shared)
    finally:
        _reader._cast_number=old
if __name__=='__main__':
    main()
