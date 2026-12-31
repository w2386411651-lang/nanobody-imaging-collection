"""Recompute aggregate-only checks and conditional printed-point bounds."""
import argparse, json, hashlib, logging
from pathlib import Path
from math import ceil
from statistics import mean,stdev
from io import BytesIO
import docx, numpy as np, pypdf
import markers, check_moments, check_pixel, verify

FILES={'rt4.pdf':'4066edd709dfd4fc4d730fb893b0fbca641787fb782cc1d123c74c921f6d191d',
       'rt4_supp.docx':'e7067c3485b9a5b6bbe6cffb09ffc0d29d477af97475749e54446193673a4abd'}
SETTINGS=[(7,2,False),(7,2,True),(6,0,False),(8,3,False),(9,4,False),(10,4,False)]

def source(folder):
    for name,digest in FILES.items():
        if hashlib.sha256((folder/name).read_bytes()).hexdigest()!=digest:
            raise ValueError(f'Please check {name} against the specified source version')
    pdf=pypdf.PdfReader(folder/'rt4.pdf')
    assert len(pdf.pages)==14
    text=' '.join(' '.join(pdf.pages[k].extract_text().split()) for k in [0,7,8,10])
    for token in ['A total of 358 lesions','Sixty-eight (62.4%)','172 (69.4%)',
                  '109 lymph node','249 bone','25 lesions detected','15 lesions detected',
                  '7.87 ± 3.16','4.32 ± 1.51','119 ± 26 and 284 ± 28','lesion-based analysis']:
        assert token in text,token
    d=docx.Document(str(folder/'rt4_supp.docx'))
    assert any('declined to undergo a biopsy' in p.text for p in d.paragraphs)
    t=d.tables[0]
    assert len(t.rows)==11 and len(t.columns)==7
    dose=[]
    for k,tracer in [(5,'FDG'),(6,'RT4')]:
        assert tracer in t.cell(0,k).text
        obs=[float(r.cells[k].text) for r in t.rows[1:]]
        dose.append([mean(obs),stdev(obs)])
    table=check_moments.read_table(folder/'rt4_supp.docx')
    assert table['FDG']==[(41,4.8,1.77,3.25,1.50),(77,4.72,1.22,2.59,1.09),(118,4.75,1.43,2.82,1.28)]
    assert table['RT4']==[(109,21.58,13.12,18.07,14.72),(249,7.83,4.32,6.19,5.14),(358,12.02,10.26,9.81,10.68)]
    a=np.asarray(pdf.pages[10].images[0].image.convert('RGB'))
    assert a.shape==(1466,1181,3)
    # Calibration based on tick and column edges, measured away from text.
    dark=lambda col: np.flatnonzero((a[:537,col]<40).all(axis=1)).tolist()
    assert dark(120)==[120,121,122,223,224,225,327,328,329,430,431,432,433,534,535,536]
    assert [y for y in dark(199) if y>=160]==[165,166,167,168,423,424,425,426,533,534,535,536]
    assert [y for y in dark(335) if y>=160]==[372,373,374,493,494,495,496,533,534,535,536]
    bars=[(535-y)*400/414 for y in (166.5,373)]
    blue=markers.pixels(a)
    assert len(blue)==10194 and len(markers.pixels(a,True))==5995
    selected=[]
    for x,y in [(284,970),(402,1049),(721,1161),(174,1004),(498,1171),(438,1126)]:
        dots=blue[((blue[:,0]-x)**2+(blue[:,1]-y)**2<100)]
        center=(dots.max(0)+dots.min(0))/2
        selected.append(float(np.linalg.norm(dots-center,axis=1).max()))
    return a,dict(sha256=FILES,table=table,table1_FDG_RT4_mean_sample_sd=dose,
                  fig6a_approx_heights=bars,selected_print_radii=selected)

def people(total):
    # Under nonnegative increments the cap condition is sharp. For the
    # alternative bar reading the calculation gives only a necessary bound.
    remaining=total-10
    by_k=[]
    for k in range(2,11):
        q,m=divmod(remaining,k-1)
        vec=[q+1]*m+[q]*(k-1-m)+[0]*(10-k)
        assert sum(vec)==remaining and len(vec)==9
        by_k.append(dict(k=k,cap_min=max(vec),squares_min=sum(x*x for x in vec),
                         equal_probability_sign_test=2**(1-k) if total==240 else None))
    return dict(net=total,remaining=remaining,largest_min=ceil(remaining/9),
                cap_guarantee_six=(remaining-1)//4,thresholds=by_k)

def main():
    if not __debug__:
        raise RuntimeError('Assertions are required')
    ap=argparse.ArgumentParser()
    ap.add_argument('--inputs',type=Path,default=Path('inputs'))
    ap.add_argument('--out',type=Path,default=Path('results.json'))
    ap.add_argument('--cert',type=Path,help='Optional locally regenerated pixel certificates')
    args=ap.parse_args()
    logging.getLogger('pypdf').setLevel(logging.ERROR)
    rgb,info=source(args.inputs)
    table=info['table']
    results=dict(source=info,patient_summary=people(240),bar_scenario=people(199),
                 added_percent_RT4=[100*68/109,100*172/249],
                 increase_percent_FDG=[100*68/41,100*172/77],
                 extra=verify.only(table),synthetic=check_moments.witnesses(table))
    results['ranks']=verify.ranks(table)
    results['markers']=[]
    certs=[]
    for r,e,s in SETTINGS:
        cert=markers.search(rgb,r,e,s)
        record=verify.confirm(rgb,cert,r,e,s)
        print('radius, calibration, exact color',r,e,s,record['counts'],flush=True)
        results['markers'].append(record)
        certs.append(cert)
    check_pixel.self_test()
    delta=check_pixel.load_panel(args.inputs/'rt4.pdf')
    mask=check_pixel.color_support(delta,0)
    results['weighted']=[check_pixel.audit(mask,r,e,0,k)
                        for r,e in [(7,2),(10,5)] for k in (1,2)]
    if args.cert:
        args.cert.write_text(json.dumps(certs),encoding='utf8')
    args.out.write_text(json.dumps(results,indent=2,allow_nan=False)+'\n',encoding='utf8')
    print('Verified 36 constructions, point certificates and disk capacities.')

if __name__=='__main__':
    main()
