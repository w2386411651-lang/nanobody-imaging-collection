"""Read three published sources independently of read_tables.py and tables.py.
Run with openpyxl 3.1.5. All source conversions and comparisons are exact.
Nothing is written to the workbooks or the result files.
"""
from pathlib import Path
import json
import sys
from decimal import Decimal
from fractions import Fraction as Q
from hashlib import sha256
from unittest.mock import patch
from collections import Counter
from statistics import mean

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent.parent / '.research-deps'))
import openpyxl
from openpyxl.utils import get_column_letter as letter
from openpyxl.utils import column_index_from_string as index

if not __debug__:
    sys.exit("Run without -O or -OO")

sources = [
    ('41467_2024_45419_MOESM7_ESM.xlsx', '6ad937c5debf5e12d439eb4d563fe9b7a07ef708a6f3447cf7a4c7c808edb818',
     ('20_shapecheck','nanobody_shapecheck_20261228'), {'Fig 2': 'EQ1:FN14', 'Supp Fig 3':'BB1:BO11'}),
    ('42003_2025_9166_MOESM3_ESM.xlsx', 'e8679e5d308d90dc4cf7b0b879d2de06f8bcb79fd1a7117668a7f8b65484436b',
     ('21_transfer','nanobody_transfer_20261228'), {'Figure S10':'A87:P121'}),
    ('41586_2025_9265_MOESM4_ESM.xlsx', '00508f871fc80600a623a70b02316138809997a9d3ac09869920f6f875286baf',
     (), {'Figure 1c':'B1:L21'})
]

def extract(source):
    name, digest, sibling, blocks = source
    candidates = [p/'source'/name for p in (ROOT, *(ROOT.parent/item for item in sibling))]
    file = next((p for p in candidates if p.is_file() and sha256(p.read_bytes()).hexdigest()==digest), None)
    assert file, ('source not found or unexpected bytes', name)
    def read():
        book = openpyxl.load_workbook(file, read_only=True, data_only=False)
        try:
            return {s:{c.coordinate:c.value for row in book[s][region] for c in row if c.value is not None}
                    for s, region in blocks.items()}
        finally:
            book.close()
    ordinary = read()
    # Keep all OOXML digits inside openpyxl, which would normally parse a float first.
    # Scope this override to one read. It changes no workbook bytes or installed files.
    with patch('openpyxl.worksheet._reader._cast_number', Decimal):
        exact = read()
    for s in ordinary:
        assert ordinary[s].keys() == exact[s].keys()
        for cell,val in ordinary[s].items():
            got = exact[s][cell]
            if type(val) in (int,float):
                assert isinstance(got,Decimal) and float(got)==float(val),(s,cell)
            else:
                assert got==val,(s,cell)
    return exact

def unique(pairs):
    d=dict(pairs)
    assert len(d)==len(pairs),'duplicate key'
    return d

def read_file(name):
    return json.loads((ROOT/name).read_text(encoding='utf-8-sig'),object_pairs_hook=unique)

def run():
    books={}
    for source in sources:
        books.update(extract(source))
    raw = read_file('raw.json')
    data = read_file('data.json')
    print('openpyxl',openpyxl.__version__,'verified three input hashes')
    flags = Counter()
    cells = {}
    def get(s,addr):
        if (s,addr) in cells:
            return cells[s,addr]
        v = books[s].get(addr)
        if v is None:
            flags['empty'] += 1
            z = None
        else:
            assert isinstance(v,(Decimal,str)),(s,addr,type(v))
            z = Q(Decimal(v))
            flags['text' if type(v)==str else 'numeric']+=1
        cells[s,addr]=z
        return z

    main={}
    extra={}
    def block(s,idx,cols,first,last):
        result={}
        for r in range(first,last+1):
            x=get(s,idx+str(r))
            assert x is not None and x>=0
            v=tuple(get(s,letter(i)+str(r)) for i in range(index(cols[0]),index(cols[1])+1))
            assert any(t is not None for t in v)
            result[r]=(x,v)
        return result

    spr='Fig 2'
    names=['1','5','6','7','13']
    for i,(x,lo,hi,end) in enumerate([('EQ','ER','ET',12),('EV','EW','EY',10),('FA','FB','FD',11),
                                       ('FF','FG','FI',12),('FK','FL','FN',10)]):
        k='SPR_'+names[i]
        assert books[spr][x+'2'].strip()=='nAb'+names[i] and books[spr][x+'3']=='Time'
        assert books[spr][lo+'3']=='RU'
        allrows = block(spr,x,(lo,hi),4,end+(names[i] in ('5','6','13')))
        main[k]={r:(t,v) for r,(t,v) in allrows.items() if t>0}
        assert set(main[k])==set(range(4,end+1))
        if len(allrows)>len(main[k]):
            extra[k+'__zero']=allrows
    for k,r,val in [('SPR_1',9,'0.4096'),('SPR_1',9,'0.4'),('SPR_6',11,'0.016')]:
        new=main[k].copy()
        new[r]=(Q(val),main[k][r][1])
        extra[k+'__label_'+val]=new

    bli='Supp Fig 3'
    assert books[bli]['BE5']==books[bli]['BF5']=='ND'
    for num,x,y in [('1','BB','BC'),('6','BH','BI'),('7','BK','BL'),('13','BN','BO')]:
        assert books[bli][x+'2']=='nAb'+num and books[bli][y+'3']=='Response (nm)'
        main['BLI_'+num]=block(bli,x,(y,y),4,10)

    tr='Figure S10'
    d2=block(tr,'A',('B','P'),89,95)
    tb=block(tr,'A',('B','J'),100,107)
    assert all(d2[i][0]==tb[i+11][0]for i in d2)
    def normalized(group,step,ref):
        reduced={}
        for r,(t,y) in group.items():
            assert len(y)%step==0
            cols=[]
            for j in range(0,len(y),step):
                valid=[q for q in y[j:j+step]if q is not None]
                cols.append(mean(valid) if valid else None)
            reduced[r]=(t,cols)
        anchor=reduced[ref][1]
        assert all(q is not None and q>0 for q in anchor)
        return {r:(x,tuple(None if z is None else z/anchor[j]*100 for j,z in enumerate(cols)))
                    for r,(x,cols) in reduced.items()}

    main['S10_B_d2']=normalized(d2,3,95)
    extra['S10_B_Tb__extra_same_scale']=normalized(tb,3,106)
    extra['S10_B_Tb__extra']=normalized(tb,3,107)
    main['S10_B_Tb']={r:v for r,v in extra['S10_B_Tb__extra_same_scale'].items() if r!=107}
    for label,cols in [('Tb',('B','D')),('d2',('E','G'))]:
        g=block(tr,'A',cols,113,120)
        assert g[120][1]==(100,100,100)
        main['S10_C_'+label]=g
    for k,g in main.items():
        if k.startswith('S10_'):
            extra[k+'__complete']={r:v for r,v in g.items() if None not in v[1]}

    mg='Figure 1c'
    assert books[mg]['C3']=='DN13-DN1' and books[mg]['F3']=='DN13'
    assert books[mg]['L5']==books[mg]['L6']=='n = 3 biological replicates'
    main['G1']=block(mg,'B',('C','E'),5,12)
    main['G2']=block(mg,'B',('F','H'),14,21)
    miss={(s,c)for (s,c),q in cells.items() if q is None}
    assert miss=={(spr,'EY7'),(tr,'H90'),(tr,'I90'),(tr,'J90'),(tr,'H107')},miss
    assert set(raw)==set(main) and len(main)==15
    assert all(sum(z is None for _,y in g.values()for z in y)==int(k in ('SPR_5','S10_B_d2')) for k,g in main.items())
    def sort_ids(g):
        return sorted(g,key=lambda r:g[r][0])
    for k,g in main.items():
        ordered=sort_ids(g)
        assert len({v[0]for v in g.values()})==len(g)
        assert [v[1]for v in raw[k]]==ordered,k
        for x,r,vs in raw[k]:
            assert type(r)==int and (Q(x),tuple(Q(z) if z is not None else None for z in vs))==g[r],(k,r)
        extra[k+'__means']={r:(x,(mean([z for z in y if z is not None]),)) for r,(x,y) in g.items()}
        for i in g:
            extra[k+'__omit_'+str(i)]={r:v for r,v in g.items() if r!=i}
        print(k,'rows',len(g),'values',sum(q is not None for _,y in g.values()for q in y))
    assert set(data)==(main.keys()|extra.keys()) and len(data)==156
    for k,g in {**main,**extra}.items():
        rec=data[k]
        assert set(rec)=={'rows','x','l','u'} and all(len(v)==len(g)for v in rec.values()),k
        assert rec['rows']==sort_ids(g),k
        for j,r in enumerate(rec['rows']):
            x,y=g[r]
            z=[v for v in y if v is not None]
            assert tuple(Q(rec[field][j])for field in ('x','l','u'))==(x,min(z),max(z)),(k,r)
    print('Source cells including zero and extra rows:',flags)
    print('Numeric text by sheet:',Counter(s for s,c in cells if isinstance(books[s].get(c),str)))
    print('Main rows:',sum(map(len,main.values())),'nonmissing values:',sum(v is not None for g in main.values()for _,y in g.values()for v in y))
    print('PASS: exact values in',len(raw),'series and',len(data),'interval sets with',sum(len(v['x'])for v in data.values()),'rows')
if __name__=='__main__':
    run()
