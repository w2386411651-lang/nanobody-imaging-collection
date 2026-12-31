"""Check key pixel coordinates on the unmodified published image."""
from pathlib import Path
from read_chart import *
import json
root=Path(__file__).resolve().parent
im=ike(root/'inputs'/'figure2.png')
masks,axis=prepare(im,'I-D')
x0,x1,y0,dy,top,left,right,col=axis
r=json.loads((root/'intervals.json').read_bytes())
for panel in ['I-C','I-D']:
    for key,num in [('main',1),('two',2)]:
        q=r[panel+'_'+key]
        b=read(prepare(im,panel),q['x'],min_ink=num)
        assert np.allclose(b,np.array(q['B'],float),equal_nan=True)
for x,i,j,k in [(226,0,926,717),(226,1,925,720),(246,3,1060,706)]:
    u=round(x0+(x1-x0)*(x-left)/(right-left))
    a,b=np.where(masks[i,:,u-1-col:u+2-col])
    assert list(zip(b+u-1,a+top))==[(j,k)]
    print('nm',x,'color index',i,'pixel',j,k,im[k,j].tolist())
print('PASS C and D')
