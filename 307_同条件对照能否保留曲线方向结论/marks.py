"""Numerical consistency check for Fig. S11A/B closed markers only.
Run python -B marks.py. Requires pdfplumber 0.11.9 and openpyxl 3.1.5.
The input bytes and PDF path identities are guarded explicitly. No chemical
identity or treatment is inferred from the spreadsheet labels.
"""
import sys
from pathlib import Path
from hashlib import sha256
import json
from statistics import mean, stdev

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / '.research-deps'))
import pdfplumber
from openpyxl import load_workbook

PDF = HERE / 'source/42003_2025_9166_MOESM1_ESM.pdf'
XLSX = HERE / 'source/42003_2025_9166_MOESM3_ESM.xlsx'
PDF_HASH = '7a448eb8083d43d5f7e60da4fc713186b090a038831b51ce00129682956fd0e2'
XLSX_HASH = 'e8679e5d308d90dc4cf7b0b879d2de06f8bcb79fd1a7117668a7f8b65484436b'
MODELS = ('plain', 'plus_label', 'plain_minus_own_zero', 'plain_minus_plus')
# Manually identified vector indices. Positions are zero-based in pdfplumber.
# Each filled marker has its outline as the next path. The x coordinate is
# checked against the grid independently of the observed y values.
SPEC = {
    'A': dict(top=4, n=3, reference='VUN400', ticks=(35, 39),
              marks={'VUN400': list(range(106, 122, 2)), 'VUN700': list(range(90, 106, 2))},
              caps=[(6, 7), (10, 11)]),
    'B': dict(top=18, n=4, reference='VUN700', ticks=(177, 181),
              marks={'VUN400': list(range(260, 276, 2)),
                     'VUN700': [245, None] + list(range(247, 259, 2))},
              caps=[(82, 83), (86, 87)])
}


def midpoint(obj):
    return ((obj['x0'] + obj['x1']) / 2, (obj['top'] + obj['bottom']) / 2)


def records(rows, cfg):
    top = cfg['top']
    n = cfg['n']
    grid = [rows[i][0] for i in range(top - 1, top + 7)]
    assert grid == sorted(set(grid)) and grid[0] == 0 and len(grid) == 8
    per_experiment = []
    for j in range(n):
        offset = 1 + 12*j
        assert rows[top-3][offset] == 'Exp ' + str(j+1)
        signals = {}
        for name, delta in [('VUN400', 0), ('VUN700', 6)]:
            k = offset + delta
            assert rows[top-2][k] == name and rows[top-2][k+3] == name + ' + GD 301'
            means = []
            for side in (k, k+3):
                triplets = [rows[i][side:side+3] for i in range(top-1, top+7)]
                assert all(len(t) == 3 and all(type(x) in (float, int) for x in t) for t in triplets)
                means.append([mean(t) for t in triplets])
            p, q = means
            signals[name] = {'plain': p, 'plus_label': q,
                             'plain_minus_own_zero': [x - p[0] for x in p],
                             'plain_minus_plus': [x - y for x, y in zip(p, q)]}
        per_experiment.append(signals)
    return grid, per_experiment


def stats(values):
    return dict(n=len(values), MAE_pp=round(mean(values), 9), max_abs_error_pp=round(max(values), 9))


def check(page, rows, cfg):
    grid, exps = records(rows, cfg)
    paths = page.curves
    y0, y100 = [midpoint(paths[idx])[1] for idx in cfg['ticks']]
    unit = (y0-y100)/100
    assert unit > 0
    full = cfg['marks']['VUN400']
    x0, x100 = [midpoint(paths[i])[0] for i in (full[0], full[-1])]
    assert x100 > x0
    primary = cfg['reference']
    errors = {m: [] for m in MODELS}
    observations = []
    for name, indices in cfg['marks'].items():
        for pos, idx in enumerate(indices):
            row = cfg['top'] + pos
            entry = dict(excel_row=row, series=name, pdf_path=idx)
            observations.append(entry)
            if idx is None:
                entry['reason'] = 'No distinct filled marker located at this x. Not imputed or scored.'
                continue
            mark, outline = paths[idx:idx+2]
            assert mark['fill'] and not outline['fill']
            assert len(mark['pts']) == (6 if name=='VUN400' else 5)
            assert abs(mark['width']-3.84)<0.02 and abs(mark['height']-3.84)<0.02
            x, y = midpoint(mark)
            assert abs((x-x0)/(x100-x0) - grid[pos]/grid[-1]) < .00049
            assert all(abs(a-b) < 0.01 for a, b in zip((x, y), midpoint(outline)))
            observed = (y0-y)/unit
            entry.update(observed_pct=round(observed, 9), comparisons={})
            for m in MODELS:
                denominators = [s[primary][m][-1] for s in exps]
                assert all(denominators)
                values = [100*s[name][m][pos]/den for s, den in zip(exps, denominators)]
                pred = mean(values)
                errors[m].append(abs(pred-observed))
                entry['comparisons'][m] = dict(predicted_pct=round(pred, 9),
                                               abs_error_pp=round(abs(pred-observed), 9))
                if name == primary and pos in (5, 6) and m == 'plain_minus_plus':
                    top, bottom = cfg['caps'][pos-5]
                    cap = [midpoint(page.lines[i]) for i in (top, bottom)]
                    assert all(abs(x-cx)<.01 for cx, cy in cap)
                    assert abs((cap[1][1]+cap[0][1])/2-y)<.01
                    sd = abs(cap[1][1]-cap[0][1])/(2*unit)
                    entry['sd_check'] = dict(cap_indices=[top, bottom], observed_pp=round(sd, 9),
                                             predicted_pp=round(stdev(values), 9),
                                             abs_error_pp=round(abs(sd-stdev(values)), 9))
    return dict(reference=primary, experiments=cfg['n'], ticks=cfg['ticks'],
                summary={k: stats(v) for k,v in errors.items()}, markers=observations), errors

def main():
    assert __debug__
    assert sha256(PDF.read_bytes()).hexdigest() == PDF_HASH
    assert sha256(XLSX.read_bytes()).hexdigest() == XLSX_HASH
    book = load_workbook(XLSX, read_only=True)
    try:
        rows = list(book['Figure S11'].iter_rows(min_row=1, max_row=25, values_only=True))
    finally:
        book.close()
    out = dict(doi='10.1038/s42003-025-09166-6', sheet='Figure S11', page=9,
               sha256={PDF.name:PDF_HASH, XLSX.name:XLSX_HASH},
               method='Triplicate means within each experiment and label. Apply each candidate calculation, '
                      'divide both series by the last value of that experiment’s reference series under the same '
                      'calculation, multiply by 100 and then average across experiments.',
               models=dict(plain='unqualified label', plus_label='label followed by + GD 301',
                           plain_minus_own_zero='plain minus its own zero-concentration triplicate mean',
                           plain_minus_plus='plain minus plus_label at the same row within each experiment'),
               limits='Post hoc descriptive comparison of plotted closed marker centers. Only four unambiguous '
                      'SD bars checked. Does not verify open-marker identity, curve fits, condition composition, '
                      'or exact original processing. Errors in percentage points (pp).', panels={})
    all_errors = {m: [] for m in MODELS}
    with pdfplumber.open(PDF) as doc:
        for label, cfg in SPEC.items():
            panel, errors = check(doc.pages[8], rows, cfg)
            out['panels'][label] = panel
            for m in MODELS:
                all_errors[m].extend(errors[m])
    assert all(len(a)==31 for a in all_errors.values())
    out['overall'] = {k: stats(v) for k,v in all_errors.items()}
    sd = [x['sd_check']['abs_error_pp'] for p in out['panels'].values()
          for x in p['markers'] if 'sd_check' in x]
    assert len(sd)==4
    out['sd_summary_plain_minus_plus'] = stats(sd)
    (HERE/'marks.json').write_bytes((json.dumps(out, indent=2, ensure_ascii=True)+'\n').encode())
    print(out['overall'])
    print(out['sd_summary_plain_minus_plus'])


if __name__ == '__main__':
    main()
