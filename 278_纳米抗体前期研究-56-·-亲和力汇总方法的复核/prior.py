"""Recalculate P and R and compare against the saved study inputs."""
from base import *
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
from zipfile import ZipFile
import subprocess,sys
if __name__=='__main__':
    z=Path('source/study55.zip')
    assert sha256(z.read_bytes()).hexdigest()=='222d34e40c7d2dcbb253e3abff57727ef90f40064d8b8150a9485e47af222cd1'
    with TemporaryDirectory()as d:
        with ZipFile(z)as f:f.extractall(d)
        r=subprocess.run([sys.executable,'-E','-B','-S','reproduce.py'],cwd=d,capture_output=True)
        if r.returncode:raise ValueError(r.stderr)
        for file in ('source/reported.csv','source/external.csv','classification.csv','joint.csv','certificates.csv','coincidence.csv','frame.csv'):
            assert Path(d,file).read_bytes()==Path('source',Path(file).name).read_bytes(),file
        sys.path.insert(0,d)
        import core
        for r in inp('source/table'):
            B=box(r,F(1,2));n=int(r['n'])
            assert core.prop(B)==[1,0,1] and core.realtest(B,n,True)=='residual'
            print(r['panel'],'two rules excluded under the original widths, free correlation passes')
    print('PASS P and R with independently unpacked study inputs')
