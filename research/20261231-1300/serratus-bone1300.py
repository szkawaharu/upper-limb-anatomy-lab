"""Independent all82 closed bone depth delta for canonical raw serratus
source. Baseline raw parent-displacement guide is diagnostic only, not
stock visual or accepted shape. Point checks not full triangle clearance."""
from pathlib import Path
import json,numpy as np,hashlib
O=Path('../grid1300');P=O/'serratus';label='serratus-canonical-chart-h12';D=O/(label+'-part');q=json.load(open(D/'receipt.json'));r=json.load(open(P/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest()
X=np.fromfile(P/'canonicalSourceMm.bin','<f8').reshape(-1,3);g=np.fromfile(P/'guideWorld.bin','<f8').reshape(-1,3)/.00555;proxy=np.fromfile(P/'proxyStatic.bin','u1').astype(bool);g[proxy]=X[proxy]
Y=np.fromfile(D/'serratus-decoded.bin','<f8').reshape(-1,3);assert H(Y.tobytes())==q['decodedSHA'];Y=Y[:len(X)]/.00555
src=Path('research/20261231-1000/contact-bone-delta1000.py').read_text();a=src.index('X=rd(');b=src.index('sr=json.load',a);src=src[:a]+"X=Xsource;V={'serratus':Xguide}\n"+src[b:];a=src.index('W={}');b=src.index('rows=[]',a);src=src[:a]+"W={'serratus':Xcandidate}\n"+src[b:]
src=src.replace("research/20261230-0330/atlas-receipt0330.json","research/20261231-0330/atlas-receipt0330.json")
src=src.replace("Path('research/20261231-1000/contact-bone-delta1000.json')","Path('../grid1300/serratus-canonical-bone1300.json')")
exec(compile(src,'serratus-independent-bone-depth','exec'),{'Xsource':X,'Xguide':g,'Xcandidate':Y})
