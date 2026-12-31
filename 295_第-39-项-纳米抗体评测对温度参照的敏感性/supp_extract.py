from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as et
import hashlib,sys,json
doc=Path(sys.argv[1]);assert hashlib.sha256(doc.read_bytes()).hexdigest()=='5d380f453ef84b991e9b144e9bfc378ef6dfafc798410ad76c8a9d39614a002d'.replace(' ','')
r=et.fromstring(ZipFile(doc).read('word/document.xml'))
def txt(x):return ''.join(c.text or ''for c in x.findall('.//{*}t')).strip()
tables=[[[txt(c)for c in row.findall('{*}tc')]for row in t.findall('{*}tr')]for t in r.findall('.//{*}tbl')]
assert len(tables[2])==57 and len(tables[3])==16
Path('source/supplement.json').write_text(json.dumps(tables[2:4],ensure_ascii=False),encoding='utf-8')
