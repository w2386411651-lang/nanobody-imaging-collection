"""Refresh embedded aggregate data in the offline view."""
from pathlib import Path
import json
p=json.loads(Path('results.json').read_text(encoding='utf8'))
d={'ranks':{k:[[x[1] for x in a] for a in v] for k,v in p['ranks'].items()},
   'markers':p['markers']}
page=Path('index.html')
text=page.read_text(encoding='utf8')
start=text.index('const data=')+len('const data=')
end=text.index(';',start)
page.write_text(text[:start]+json.dumps(d,separators=(',',':'))+text[end:],encoding='utf8',newline='\n')
