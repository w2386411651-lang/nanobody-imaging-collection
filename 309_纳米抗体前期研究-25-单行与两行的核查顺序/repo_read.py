"""Read only the 16 published dose-response summaries from MBDB 10.71479/5s81t-w6s49."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from zipfile import ZipFile
from xml.etree import ElementTree as ET
import json

DIR = Path(__file__).resolve().parent / 'source'
SOURCE = DIR / 'B09_CompareResultsRawData.xlsx'
DIGEST = 'a1e38d5f6a952a591535a3ce27405b981931c89aadbbba272f728b4c5e167ae2'

def require(test,msg):
    if not test:
        raise ValueError(msg)

def extract():
    require(sha256(SOURCE.read_bytes()).hexdigest()==DIGEST,'Different MBDB source file')
    with ZipFile(SOURCE) as z:
        book = ET.fromstring(z.read('xl/workbook.xml'))
        sheets = book.findall('.//{*}sheet')
        require([s.get('name')for s in sheets]==['Export','Fit-Values'],'Unexpected sheet names')
        rid = sheets[0].get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id')
        rel = ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        dst, = [v.get('Target') for v in rel if v.get('Id')==rid]
        require(dst in ('worksheets/sheet1.xml','/xl/worksheets/sheet1.xml'),'Sheet relationship')
        rows = ET.fromstring(z.read('xl/worksheets/sheet1.xml'))
        ss = [''.join(s.itertext()) for s in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        table = {}
        for cell in rows.findall('.//{*}c'):
            addr = cell.get('r')
            value = cell.findtext('{*}v')
            if value is None:
                continue
            require(cell.find('{*}f') is None and addr not in table,'Invalid cell '+addr)
            table[addr] = ss[int(value)] if cell.get('t')=='s' else value
    for addr,expected in {'A36':'Bound','A37':'Unbound','B18':'nM','A43':'Dose Response Curve',
                          'A44':'Dose','B44':'Response','C44':'Err-Values'}.items():
        require(table[addr]==expected,'Unexpected header '+addr)
    require(F(table['B36']) < F(table['B37'])==F('929.479610268114'),'Response direction')
    result = []
    for row in range(45,61):
        x,y,e = [F(table[col+str(row)])for col in 'ABC']
        require(x>0 and e>=0 and (not result or x>F(result[-1][0])),'Dose or error')
        result.append([str(x),row,[str(y)]])
    return {'MST_B09':result}

if __name__=='__main__':
    data=extract()
    content=(json.dumps(data,indent=1)+'\n').encode('utf8')
    (DIR/'repo.json').write_bytes(content)
    print('MBDB MST_B09 16 summarized responses, no fit curve, SHA256',sha256(content).hexdigest())
