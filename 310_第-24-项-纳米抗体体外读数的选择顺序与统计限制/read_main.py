"""Read exact Figure 1c values from original OOXML and check published.json."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from posixpath import join, normpath
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile, BadZipFile

ROOT = Path(__file__).resolve().parent
BOOK = '41586_2025_9265_MOESM4_ESM.xlsx'
EXPECTED = '00508f871fc80600a623a70b02316138809997a9d3ac09869920f6f875286baf'
XML = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
RID = '{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id'


def require(test,msg):
    if not test:
        raise ValueError(msg)


def unique(pairs):
    out = dict(pairs)
    require(len(out)==len(pairs),'duplicate JSON key')
    return out


def locate():
    paths = [ROOT/'source'/BOOK]
    for folder in ('nanobody_mixture_20261228','23_mixture'):
        paths.append(ROOT.parent/folder/'source'/BOOK)
    found = next((p for p in paths if p.is_file()),None)
    require(found is not None,'workbook not found, use --workbook PATH')
    return found


def extract(path):
    digest = sha256(path.read_bytes()).hexdigest()
    require(digest==EXPECTED,'source workbook differs from prior archived copy')
    with ZipFile(path) as z:
        workbook = ET.fromstring(z.read('xl/workbook.xml'))
        links = ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        names = {v.get('Id'):v.get('Target') for v in links}
        matches = [q for q in workbook.iter(XML+'sheet') if q.get('name')=='Figure 1c']
        require(len(matches)==1,'expected Figure 1c exactly once')
        entry = normpath(join('xl',names[matches[0].get(RID)])).lstrip('/')
        sheet = ET.fromstring(z.read(entry))
        strings = ET.fromstring(z.read('xl/sharedStrings.xml'))
        text = [''.join(t.text or '' for t in node.iter(XML+'t')) for node in strings]
    values = {}
    for cell in sheet.iter(XML+'c'):
        ref = cell.get('r')
        value = cell.findtext(XML+'v')
        if value is None:
            continue
        kind = cell.get('t','n')
        if kind=='s':
            value = text[int(value)]
        require(ref not in values,'duplicate workbook cell '+ref)
        values[ref] = value.strip()
    for cell,want in {'C3':'DN13-DN1','F3':'DN13','B3':'[Nanobody] nM',
                      'L5':'n = 3 biological replicates','L6':'n = 3 biological replicates'}.items():
        require(values[cell]==want,f'changed header at {cell}')
    extracted = {}
    for key,start,cols in (('G1',5,'CDE'),('G2',14,'FGH')):
        rows = []
        for i in range(start,start+8):
            x = str(Fraction(values[f'B{i}']))
            y = [str(Fraction(values[f'{col}{i}'])) for col in cols]
            rows.append([x,i,y])
        extracted[key] = rows
    return extracted,digest


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--workbook',type=Path)
    cli.add_argument('--data',type=Path,default=ROOT/'source'/'published.json')
    args = cli.parse_args()
    observed,digest = extract(args.workbook or locate())
    submitted = json.loads(args.data.read_text(encoding='utf-8-sig'),object_pairs_hook=unique)
    require(type(submitted) is dict and observed.keys()==submitted.keys(),'unexpected series')
    for key,rows in observed.items():
        require(len(submitted[key])==len(rows),key+' row count')
        for row,item in zip(rows,submitted[key]):
            require(type(item) is list and item==row and type(item[1]) is int,
                    f'{key} mismatch at original row {row[1]}')
    print('PASS. Figure 1c: 16 row IDs, 16 x values and 48 responses agree exactly.')
    print('SHA-256',digest)


if __name__=='__main__':
    try:
        main()
    except (OSError,ValueError,KeyError,TypeError,BadZipFile,ET.ParseError) as exc:
        sys.exit(f'REJECT. {exc}')
