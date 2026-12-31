"""Generate a local, anonymous numerical audit from PMC12131814.1."""
from pathlib import Path
import hashlib,json,csv,io
import numpy as np
from lines import load_pdf,integrate
from axes7 import analyze,optical
from conserve import read,mixture,combined,mass_test
from moment import transport,common_shift

def emit(name,rows):
    fp=io.StringIO(newline='')
    csv.writer(fp,lineterminator='\n').writerows(rows)
    Path(name).write_bytes(fp.getvalue().encode())

def main():
    folder=Path('inputs')
    for name,(_,digest) in json.loads(Path('sources.json').read_bytes()).items():
        assert hashlib.sha256((folder/name).read_bytes()).hexdigest()==digest
    obs=read(folder/'PMC12131814.1.xml')
    six,seven=load_pdf(folder/'PMC12131814.1.pdf')
    panels=[]
    curves=[['panel','s_display','nanobody_pixels','sfGFP_pixels']]
    for code in 'BC':
        z,t=integrate(six,code)
        panels.append(z)
        curves.extend([[code,*v] for v in t])
    ms=[mixture(obs,i,v) for i,v in enumerate(panels)]
    z=analyze(seven,obs['x'])
    z['optical']={str(v):[optical(z,v,False),optical(z,v,True)] for v in (2,4,8,12)}
    moments=[transport(six,code,v['axis'],m) for code,v,m in zip('BC',panels,ms)]
    q=dict(observed=obs,plots=panels,mixtures=ms,combined=combined(ms,panels),moments=moments,
           alternative=common_shift(six,panels,ms,moments),mass=mass_test(obs),axis_audit=z)
    Path('results.json').write_bytes((json.dumps(q,indent=2,default=float,allow_nan=False)+'\n').encode())
    emit('traces.csv',curves)
    emit('areas.csv',[['panel','molar_cap','molar_free_min','signal_low','signal_high','max_low_wide','required_gain',
                        'gain_lo_wide','gain_hi_wide']]+[[code,v['cap'],1-v['cap'],w['central']['low'],w['central']['high'],
                            w['variations'][-1]['low'][1],v['gain'],*v['sensitivity'][-1]['required']]
                           for code,v,w in zip('BC',ms,panels)])
    emit('axes.csv',[['position','ratio_by_text','mixture_fraction','A_display','empirical_x','A_error_empirical_px',
                      'B_fraction_display','B_cap_sfGFP','over_cap_pad8']]+
        [[j+1,c/100,c/(100+c),z['a1'][j][0],z['expected']['empirical'][j],z['errs']['empirical'][j],
          *([z['b1'][j][1],c/100,int(j+1 in z['sensitivity']['8']['incompatible'])] if j<9 else ['','',''])]
          for j,c in enumerate(obs['x'])])
    print('PASS source digests, 2 panels, 14 A positions, 9 individually aligned B positions.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled.')
    main()
