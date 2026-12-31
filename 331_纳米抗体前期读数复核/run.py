"""Regenerate aggregate results and portable numeric ledger. Standard library only."""
from pathlib import Path
import json,io,csv
import fractions_audit as cf
import twopeaks as pk

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled.')
    d=json.loads(Path('observed.json').read_bytes())
    result={'areas':pk.audit(d),'activity':cf.audit(d)}
    s=json.dumps(result,default=float,ensure_ascii=True,indent=2,allow_nan=False)
    Path('results.json').write_bytes((s+'\n').encode())
    table=io.StringIO(newline='')
    w=csv.writer(table,lineterminator='\n')
    w.writerow(['study','row_1based','total_M','active_M','printed_ratio_pct','computed_pct',
                'conc_lo_pct','conc_hi_pct','joint_lo_pct','joint_hi_pct','soluble_pct','conditional_start_pct'])
    for k,items in [('H','rows'),('R','comparisons')]:
        for j,z in enumerate(result['activity'][items]):
            raw=d[k][j]
            c,a,f=raw[1:4] if k=='H' else raw
            nums=[z['value'],*z['rounded_conc'],*z['joint']]
            tail=[raw[0],f"{float(z['parts'][2]*100):.9f}"] if k=='H' else ['','']
            w.writerow([k,j+1,c,a,f,*[f'{float(v*100):.9f}' for v in nums],*tail])
    Path('ratios.csv').write_bytes(table.getvalue().encode())
    print('Wrote results.json and ratios.csv')
