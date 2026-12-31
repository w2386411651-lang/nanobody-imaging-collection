import argparse,hashlib,json,logging
from pathlib import Path
from xml.etree import ElementTree as ET
import area,figure,bounds

def verify(d):
    sources=json.loads(Path(__file__).with_name('sources.json').read_bytes())
    for name,(url,digest) in sources.items():
        if hashlib.sha256((d/name).read_bytes()).hexdigest()!=digest:
            raise ValueError('Source version changed: '+name)
    def text(el):return ' '.join(''.join(el.itertext()).split())
    k=ET.parse(d/'PMC5962586.1.xml')
    cap=text(k.findall('.//fig')[1].find('caption'))
    assert 'full set of 68 binders' in cap and 'separately ranked by size' in cap
    assert 'same nanobody' in cap and 'right of the colored' in cap
    body=text(k.find('.//body'))
    assert all(v+'%' in body for series in figure.labels.values() for v in series)
    f=ET.parse(d/'PMC13772841.1.xml')
    assert 'SEC Main % and SEC Main AUC' in text(f.find('.//body'))
    assert any('Figure S5.tif' in text(el) and 'SM0524.tif' in ET.tostring(el,encoding='unicode')
               for el in f.findall('.//supplementary-material'))

def main():
    if not __debug__:raise SystemExit('Run without -O to retain source checks.')
    parser=argparse.ArgumentParser()
    parser.add_argument('--inputs',type=Path,default=Path('inputs'))
    parser.add_argument('--out',type=Path,default=Path('results.json'))
    args=parser.parse_args()
    d=args.inputs
    logging.getLogger('pypdf').setLevel(logging.ERROR)
    verify(d)
    fig=figure.analyze(d/'kunz18.pdf')
    result={'figure':fig,'bounds':bounds.analyze(fig),'areas':area.analyze(d/'fricke_s5.tif')}
    args.out.write_bytes((json.dumps(result,indent=2,ensure_ascii=False)+'\n').encode('utf-8'))
    print('Recomputed',args.out)
if __name__=='__main__':main()
