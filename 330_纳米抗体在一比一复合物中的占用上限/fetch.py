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
