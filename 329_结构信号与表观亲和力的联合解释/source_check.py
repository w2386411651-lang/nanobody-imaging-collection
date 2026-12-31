"""Extract the two displayed columns only. Optional --fetch obtains a single public article."""
import argparse, hashlib, json, logging, csv, re
from pathlib import Path
from urllib.request import urlopen
from pypdf import PdfReader
logging.getLogger("pypdf").setLevel(logging.ERROR)
if not __debug__: raise SystemExit("Assertions required")
arg=argparse.ArgumentParser()
arg.add_argument("--fetch",action="store_true")
fetch=arg.parse_args().fetch
meta=json.loads(Path("sources.json").read_bytes())["primary"]
f=Path("inputs/dumoulin.pdf")
if f.exists():
    b=f.read_bytes()
elif fetch:
    with urlopen(meta["url"],timeout=70) as r: b=r.read()
else:
    raise SystemExit("Source PDF missing. Run with --fetch or put the cited PDF at inputs/dumoulin.pdf")
if hashlib.sha256(b).hexdigest()!=meta["sha256"]:raise ValueError("Different source version")
if not f.exists():
    f.parent.mkdir(exist_ok=True)
    with f.open("xb") as out:out.write(b)
pdf=PdfReader(f)
text=pdf.pages[meta["page"]-1].extract_text().split("Table 5. Overview")[1]
assert 'K D (native)/' in text and 'K D (heated)' in text and 'Reversibility' in text
rows=[t.split() for t in text.splitlines() if t.startswith('cAb-')]
assert len(rows)==6 and sum(t[-1]=='ND' for t in rows)==2
data=list(csv.DictReader(Path('observed.csv').read_text(encoding="utf8").splitlines()))
assert [int(v['table_row']) for v in data]==[1,2,6]
for v in data:
    t=rows[int(v['table_row'])-1]
    assert [v['label'],v['cd_percent'],v['ratio_printed']]==[t[0],*t[-2:]]
assert 'homogeneous 1:1 association model' in pdf.pages[13].extract_text()
print("PASS hash, table headers, 6 rows, 2 not determined, 3 selected records and binding model.")
