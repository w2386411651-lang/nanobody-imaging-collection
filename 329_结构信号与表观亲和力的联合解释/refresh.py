from pathlib import Path
import json,re
f=Path('index.html')
data=json.dumps(json.loads(Path('results.json').read_bytes()),separators=(',',':'),ensure_ascii=False,allow_nan=False)
if '<' in data:raise ValueError('Unexpected markup')
s,n=re.subn('(<script type="application/json" id="data">).*?(</script>)',lambda m:m[1]+data+m[2],f.read_text('utf8'),flags=re.S)
assert n==1
f.write_bytes(s.encode('utf8'))
