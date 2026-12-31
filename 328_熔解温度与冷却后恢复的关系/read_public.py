"""Read published aggregate measurement fields only; no script execution. Network requires --fetch."""
from pathlib import Path
import base64,hashlib,json,sys,re,io,zipfile
from collections import Counter
from urllib.request import urlopen
from xml.etree import ElementTree as E
meta=json.loads(Path("sources.json").read_bytes())
def checked(name,url,key,fetch=False):
    path=Path('inputs')/name
    if path.exists(): b=path.read_bytes()
    elif fetch:
        with urlopen(url,timeout=90) as f:b=f.read()
    else:raise FileNotFoundError("Missing "+str(path))
    if hashlib.sha256(b).hexdigest()!=key:raise ValueError("Source hash changed "+name)
    if not path.exists():path.write_bytes(b)
    return b
def blob(raw):
    return hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
def obtain_blob(key,fetch=False):
    path=Path('inputs')/(key+'.bin')
    if path.is_file():payload=path.read_bytes()
    elif fetch:
        url='https://api.github.com/repos/'+meta['repository']+'/git/blobs/'+key
        with urlopen(url,timeout=90) as f:payload=base64.b64decode(json.load(f)['content'])
    else:raise FileNotFoundError("Run read_public.py --fetch for archive check")
    if blob(payload)!=key:raise ValueError("Version differs from repository")
    if not path.is_file():path.write_bytes(payload)
    return payload
def extract_bytes(raw):
    # Static JSON literal only, never execute downloaded JavaScript.
    s=raw.decode("utf8")
    k=s.rfind("JSON.parse('",0,s.index("Refolding (%)"))
    assert k>=0
    q=s[k+12:s.index("')",k+12)]
    assert q.startswith('[{') and q.endswith('}]')
    return q.replace(r"\x",r"\u00").encode()
def parse(b):
    r=json.loads(b)
    rows=[(v['Info']['Reference']['DOI'],v['Origin']['Source']['value'],
           v['Tm']['Circular dichroism']['value'],v['Tm']['Refolding (%)']['value']) for v in r]
    assert all(y is None or x is not None and 0<=y<=100 for _,_,x,y in rows)
    return rows,dict(n=len(rows),references=len(set(k for k,*_ in rows)),species=dict(Counter(s for k,s,x,y in rows)),
        by_method={m:sum(t['Tm'][m]['value'] is not None for t in r) for m in r[0]['Tm']})
def primary(fetch=False):
    d=meta['source']
    file=Path('inputs/database.json')
    if not file.is_file() and fetch:file.write_bytes(obtain_blob(d['blob'],True))
    b=checked('database.json',d['url_raw'],d['sha256'])
    assert blob(b)==d['blob']
    return parse(b)
def txt(t):return ' '.join(''.join(t.itertext()).split())
def article(id):
    name='PMC'+id+'.xml'
    return E.fromstring(checked(name,None,meta['sha256'][name]))
def cd(rows):
    return Counter(z for z in rows if z[2] is not None)
def versions(fetch=False):
    base,c=primary(fetch);out=[c]
    for r in meta['public_pages']:
        data,stat=parse(extract_bytes(obtain_blob(r['asset'],fetch)))
        assert cd(base)==cd(data)
        out.append(dict(ref=r['ref'],**stat))
    for url in meta['other_urls']:
        name=url.rsplit('/',1)[-1].replace('.1.xml','.xml')
        checked(name,url,meta["sha256"][name],fetch)
    a=txt(article('10091358').find('.//body'))
    assert '564 Nbs' in a and '65 publications' in a and '0.63' in a and '0.64' in a
    with zipfile.ZipFile('inputs/baad021_supp.zip') as z:
        with zipfile.ZipFile(io.BytesIO(z.read('suppl_data/NbThermo_SI_revised.docx'))) as d:
            doc=E.fromstring(d.read('word/document.xml'))
            assert len(doc.findall('.//{*}tbl'))==1
    Path('versions.json').write_bytes((json.dumps(out,indent=2)+'\n').encode())
    print('PASS',[(v['n'],v['references']) for v in out],len(cd(base)),sum(cd(base).values()),'CD fields agree including multiplicities.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    Path('inputs').mkdir(exist_ok=True)
    versions('--fetch' in sys.argv)
