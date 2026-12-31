"""Rebuild study-level summaries only, using local copies of public sources."""
import argparse, hashlib, json, re
from xml.etree import ElementTree as ET
from pathlib import Path
import bounds, kunz, kunz_checks, cap_bounds, tie_check

FILES={'PMC13772841.1.xml':'102dc0f5d15f1fba90cad1693fdfeae5e8e10382176c76f270ba4021c1e0fd07',
       'f3.webp':'6d3a688b74e5af72f6b9968ec683d412a36ed1ae246bccec230e37b1375adbc4',
       'KMAB_A_2755649_SM0535.xlsx':tie_check.HASH,'kunz17.pdf':kunz.SHA256}

def text(x):return ' '.join(''.join(x.itertext()).split())

def source(folder):
    for name,h in FILES.items():
        if hashlib.sha256((folder/name).read_bytes()).hexdigest()!=h:
            raise ValueError('Mismatch in '+name)
    root=ET.parse(folder/'PMC13772841.1.xml')
    assert '10.1080/19420862.2026.2755649' in [text(a) for a in root.iter('article-id')]
    prose=' '.join(text(t) for t in root.iter('p'))
    for s in ('characterized 181 untagged','Tm1 and Tsize are only mildly correlated (ρ = 0.29, p = 8.1E-05)',
              'assigned a Tsize value of 95 °C','Spearman’s rank‑order correlation'):
        assert s in prose,s
    figure=next(q for q in root.iter('fig') if 'KMAB_A_2755649_F0003_OC' in str([g.attrib for g in q.iter('graphic')]))
    counts=[]
    for side in ['G','H']:
        part=text(figure).split(side+') NanoDSF')[-1].split('Histogram bin counts: ')[1].split('.')[0]
        counts.append([int(i) for i in re.findall('[0-9]+',part)])
    assert counts==[list(cap_bounds.X_HIST),list(cap_bounds.Y_LOW)+[0,0,81]]
    assert list(map(sum,counts))==[175,179]
    return dict(sha256=FILES,figure3_G_H=counts,reported_rho=.29,reported_p=8.1e-5)

def main(folder):
    q=source(folder)
    print('Source and printed marginal counts verified.',flush=True)
    ties=tie_check.summary(folder/'KMAB_A_2755649_SM0535.xlsx')
    raw=bounds.compute()
    cap=cap_bounds.compute()
    print('Rank bounds, ties and counterexamples ready.',flush=True)
    path=folder/'kunz17.pdf'
    obs=kunz.analyze(path)
    checks=kunz_checks.analyze(path)
    for a,b in zip(obs['marker_and_whisker_bounds'],checks['independent'],strict=True):
        assert a['strict_reversal_range']==[b['strict_dp_min'],b['strict_dp_max']]
        assert a['reversal_range_ties_allowed'][0]==b['ties_allowed_lower']
    return dict(source=q,fricke=raw,conditional_ties=ties,cap=cap,kunz=obs,kunz_check=checks)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable checks')
    p=argparse.ArgumentParser()
    p.add_argument('--inputs',type=Path,default=Path('inputs'))
    p.add_argument('--out',type=Path,default=Path('results.json'))
    args=p.parse_args()
    out=main(args.inputs)
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('Paired plot and independent checks agree.')
