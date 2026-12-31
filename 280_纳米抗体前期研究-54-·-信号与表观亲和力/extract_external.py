"""Extract three numerical columns of Table 1, retaining the method footnote."""
from study import *
import xml.etree.ElementTree as ET
import hashlib,sys
def extract():
    f=Path(sys.argv[1] if len(sys.argv)>1 else 'tmp/Fridy.xml')
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='bf4600e4b755d72f7778187bca5894191ab32d39f2dd36d777f88790f65f5f9f'
    table=ET.parse(f).find(".//table-wrap[@id='T1']")
    rows=table.findall('.//tbody/tr')
    assert len(rows[25].findall('td'))==1
    out=[]
    for i,r in enumerate(rows[:25],1):
        k,a,b=r.findall('td')[2:5]
        assert a.text and b.text
        method1=method2=''
        link=k.find('xref')
        if link is not None:
            assert link.get('rid')=='TFN1'
            method2=k.text.strip().replace(',','')
            if link.tail:
                assert i==1 and link.tail.startswith(', ')
                method1=link.tail[2:]
        else:method1=k.text.strip()
        out.append((i,method1,method2,a.text.strip(),b.text.strip()))
    put('source/signal','row standard footnote signal1 signal2',out)
if __name__=='__main__':extract()
