"""Optional source comparison, reads local files only. R rows have two manual transcriptions."""
from pathlib import Path
from hashlib import sha256
import json,io,zipfile,re
from xml.etree import ElementTree as ET
from lxml import html
from pypdf import PdfReader
from PIL import Image
if not __debug__:raise SystemExit('Enable assertions.')
def words(t):
    return ' '.join(''.join(t.itertext()).split())
def cells(t):
    return [[words(v) for v in row] for row in t.findall('.//tr')]
d=json.loads(Path('observed.json').read_bytes())
folder=Path('inputs')
for k,(_,digest) in json.loads(Path('sources.json').read_bytes()).items():
    assert sha256((folder/k).read_bytes()).hexdigest()==digest
a=ET.parse(folder/'2026.xml')
sec=a.find(".//sec[@id='Sec8']")
p=next(words(t) for t in sec.findall('p') if '87.33' in words(t))
pairs=re.findall(r'(\d+\.\d+)% ± (\d+\.\d+)%',p)
assert [list(z) for z in pairs]==list(d['peak'].values())
for key in d['controls']:
    rows=cells(a.find(".//table-wrap[@id='%s']"%key))[1:]
    parsed=[[v.split('±')[0].strip() for v in row[-2:]] for row in rows]
    assert parsed[:5]==d['controls'][key]
    if key=='Tab1':assert parsed[5]==d['Tab1_average']
pdf=PdfReader(folder/'2026.pdf')
def text(i):return re.sub(r'\s+','',pdf.pages[i-1].extract_text())
assert '96.9±3.16.2±3.1' in text(4)
for x,y in pairs:assert x+'%±'+y+'%' in text(5)
z=zipfile.ZipFile(folder/'2026.docx')
doc=ET.fromstring(z.read('word/document.xml'))
figs=[words(h) for h in doc.findall('.//{*}p') if words(h).startswith('Figure S')]
assert len(figs)==10 and 'Gamma' in figs[4] and 'Gamma' in figs[6]
for j in (5,6,7,8):
    im=Image.open(io.BytesIO(z.read('word/media/image%d.png'%j))).convert('RGB')
    assert im.size==(763,402)
    if j==7:
        proj=[x for x in range(66,722) if any(im.getpixel((x,y))==(0,255,0) for y in range(17,373))]
        assert (min(proj),max(proj))==(241,306)
print('PASS 2026 XML, PDF, DOCX. Five pairs, ten control rows, supplement assets.')
path=folder/'2019.html'
if path.is_file():
    a=html.fromstring(path.read_text(encoding='utf8'))
    def section(n):return words(a.get_element_by_id('pro3712-sec-%04d'%n))
    table=a.get_element_by_id('pro3712-tbl-0005')
    raw=table.xpath('.//tr')
    got=[[words(c).replace('‐','-').replace('%','') for c in row][1:] for row in raw[1:]]
    assert got==[row[:4] for row in d['H']]
    assert 'soluble fraction' in section(10)
    assert '18%' in section(5)
    assert all(t in section(6) for t in ('32/68','62/38','100%'))
    assert [r[4] for r in d['H']]==['32','62','100']
    fig=words(a.get_element_by_id('pro3712-fig-0009'))
    v=dict(re.findall(r'\(([abc])\) (\d\.\d+) nM',fig))
    assert [v[r[-1]] for r in d['H']]==[r[5] for r in d['H']]
    assert '~1 nM' in fig and '1 nM' in section(28)
    print('PASS 2019 Table 5, Fig 9, nominal vs approximate, text ratios. Label mapping reviewed manually.')
else:print('SKIPPED 2019. Save the cited public article as inputs/2019.html to check.')
print('Manual only: R Table 2, publisher-index and full-text mirror; no local PDF checksum.')
