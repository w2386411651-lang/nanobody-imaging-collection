"""Fill the local chart from verified aggregates. No network."""
from pathlib import Path
import json,re
p=Path('index.html')
s=p.read_text(encoding='utf-8')
q=json.loads(Path('results.json').read_text(encoding='utf-8'))
data={'raw':json.loads(Path('observed.json').read_bytes()),**q}
body=json.dumps(data,separators=(',',':'))
assert '<' not in body
html,n=re.subn('(<script id="local" type="application/json">).*?(</script>)',lambda m:m[1]+body+m[2],s,flags=re.S)
assert n==1
p.write_bytes(html.encode('utf-8'))
