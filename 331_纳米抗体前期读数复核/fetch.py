"""Optional. Fetch only the cited public originals to a local inputs directory."""
from pathlib import Path
from urllib.request import urlopen
import json,hashlib
base=Path(__file__).parent
src=json.loads((base/'sources.json').read_text(encoding='utf-8'))
d=base/'inputs'
d.mkdir(exist_ok=True)
for name,(url,digest) in src.items():
    p=d/name
    if p.exists():
        b=p.read_bytes()
    else:
        with urlopen(url,timeout=90) as f:b=f.read()
    if hashlib.sha256(b).hexdigest()!=digest:
        raise ValueError('Source version differs: '+name)
    if not p.exists():
        with p.open('xb') as f:f.write(b)
    print(name,'OK')

# PMC HTML contains dynamic sections. Validate the scientific fields in check_sources.py.
import sys
if '--with-html' in sys.argv:
    url='https://pmc.ncbi.nlm.nih.gov/articles/PMC6739820/'
    target=d/'2019.html'
    if not target.exists():
        with urlopen(url,timeout=60) as r:body=r.read()
        if b'pro3712-tbl-0005' not in body:raise ValueError('2019 article unavailable. Save public HTML manually when accessible.')
        with target.open('xb') as f:f.write(body)
    print('2019 HTML present. Run check_sources.py to check fields.')
