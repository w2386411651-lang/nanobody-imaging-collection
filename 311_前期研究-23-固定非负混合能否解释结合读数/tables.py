from fractions import Fraction as F
import xml.etree.ElementTree as ET
from zipfile import ZipFile
from pathlib import Path
import re,hashlib
def sheet(file,tab,limit=0):
 with ZipFile(file)as z:
  w=ET.fromstring(z.read('xl/workbook.xml'));sheets=w.findall('.//{*}sheet')
  idx=[i.get('name')for i in sheets].index(tab)
  rel=list(sheets[idx].attrib.values())[-1]
  refs=ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
  name=next(p.get('Target')for p in refs if p.get('Id')==rel)
  file=name.lstrip('/')if name.startswith('/')else 'xl/'+name
  ss=[''.join(t.itertext())for t in ET.fromstring(z.read('xl/sharedStrings.xml'))]if 'xl/sharedStrings.xml'in z.namelist()else []
  with z.open(file)as src:
   for tag,row in ET.iterparse(src,events=['end']):
    if not row.tag.endswith('}row'):continue
    k=int(row.get('r'))
    if limit and k>limit:return
    data={}
    for c in row:
     v=c.findtext('{*}v')
     if v is None:continue
     if c.get('t')=='s':v=ss[int(v)]
     try:v=F(v)
     except ValueError:continue
     data[re.sub('[0-9]','',c.get('r'))]=v
    yield k,data
    row.clear()
def col(n):
 s=''
 while n>=0:n,d=divmod(n,26);s=chr(d+65)+s;n-=1
 return s
