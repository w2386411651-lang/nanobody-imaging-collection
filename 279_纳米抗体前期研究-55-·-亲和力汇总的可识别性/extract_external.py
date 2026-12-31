from pathlib import Path
import xml.etree.ElementTree as ET
import sys,hashlib
from core import put
p=Path(sys.argv[1]if len(sys.argv)>1 else "tmp/ind.xml")
t=ET.fromstring(p.read_bytes());table=t.find(".//table-wrap[@id='t0001']")
flat=lambda z:"".join(z.itertext()).strip()
rows=table.findall('.//tbody/tr')

assert hashlib.sha256(p.read_bytes()).hexdigest()=='165a4153c22670a525e787fe9d247d64c7f032a8a3beab5f4d6dea0cbba55bae'
assert 'triplicate' in flat(table.find('.//table-wrap-foot'))
assert len(rows)==8
out=[]
for i,r in enumerate(rows,1):
    v=[flat(x).replace('∙10','E').replace('−','-')for x in r[6:12]]
    assert len(v)==6 and all('E'in x for x in v)
    out.append((i,'E',v[2],v[4],v[0],v[3],v[5],v[1],3))
put('source/external','row block X Y Z u v w n',out)
