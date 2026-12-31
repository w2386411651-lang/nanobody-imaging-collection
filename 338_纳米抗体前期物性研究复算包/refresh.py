"""Refresh aggregate data embedded in the portable HTML file."""
from pathlib import Path
import json
q=json.loads(Path('results.json').read_text(encoding='utf8'))
obj={'q':q['fricke']['orthogonal'],'k':q['kunz']['marker_and_whisker_bounds']}
p=Path('index.html')
s=p.read_text(encoding='utf8')
start=s.index('const data=')+len('const data=')
end=s.index(';',start)
p.write_text(s[:start]+json.dumps(obj,separators=(',',':'))+s[end:],encoding='utf8',newline='\n')
