"""Independent full82 point bone audit after paired coupling, comparing
each chart against its separately checked initial field. Counts remain
point-only not full triangle clearance."""
from pathlib import Path
import numpy as np,json,sys,hashlib
mode=sys.argv[1];O=Path('../grid1300');L=Path('../grid1200');label=f'joint-native-serratus-{mode}-h12';P=O/'serratus';H=lambda b:hashlib.sha256(b).hexdigest()
def read(root,k,name,count):
 p=root/(k+'-part');r=json.load(open(p/'receipt.json'));b=(p/(name+'-decoded.bin')).read_bytes();assert H(b)==r['decodedSHA'];return np.frombuffer(b,'<f8').reshape(-1,3)[:count]/.00555
X0=np.fromfile('/tmp/native-lat-field0200/sourceFloat32.bin','<f4').reshape(-1,3).astype(float)/.00555;X1=np.fromfile(P/'canonicalSourceMm.bin','<f8').reshape(-1,3)
V0=read(L,f'commoncoarsecover-{mode}-h12-p000-w5',mode,len(X0));W0=read(L,label+'-lat',mode,len(X0));V1=read(O,'serratus-canonical-chart-h12','serratus',len(X1));W1=read(O,label+'-serratus','serratus',len(X1))
src=Path('research/20261231-1000/contact-bone-delta1000.py').read_text();a=src.index('X=rd(');b=src.index('sr=json.load',a);src=src[:a]+"V={'lat':V0,'serratus':V1};sources={'lat':X0,'serratus':X1}\n"+src[b:];a=src.index('W={}');b=src.index('rows=[]',a);src=src[:a]+"W={'lat':W0,'serratus':W1}\n"+src[b:];src=src.replace("research/20261230-0330/atlas-receipt0330.json","research/20261231-0330/atlas-receipt0330.json")
src=src.replace(";d0=depth(di,X,lo,hi)","").replace(" for m,z in V.items():\n  before="," for m,z in V.items():\n  d0=depth(di,sources[m],lo,hi);before=")
src=src.replace("Path('research/20261231-1000/contact-bone-delta1000.json')","Path('../grid1300')/f'joint-bone-{mode}-1300.json'").replace("Path('../grid1300')/f'joint-bone-{mode}-1300.json'.write_text","(Path('../grid1300')/f'joint-bone-{mode}-1300.json').write_text")
exec(compile(src,'paired-independent-bone-depth','exec'),{'V0':V0,'W0':W0,'V1':V1,'W1':W1,'X0':X0,'X1':X1,'mode':mode})
