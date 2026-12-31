import json,re
from pathlib import Path
data=json.dumps(json.loads(Path('sensitivity.json').read_bytes()),separators=(',',':'),allow_nan=False)
assert '<' not in data
p=Path('index.html')
s,n=re.subn('(<script type="application/json" id="data">).*?(</script>)',lambda m:m[1]+data+m[2],p.read_text('utf8'),flags=re.S)
assert n==1
p.write_bytes(s.encode('utf-8'))
