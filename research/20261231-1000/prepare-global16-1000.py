from pathlib import Path
import numpy as np,json,hashlib
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));q=M['files']['sourceFloat32'];b=(P/q['file']).read_bytes();assert hashlib.sha256(b).hexdigest()==q['sha256'];X=np.frombuffer(b,q['dtype']).reshape(q['shape']).astype(float)/.00555
h=16.;lo=np.floor(X.min(0)/h)*h-h;hi=np.ceil(X.max(0)/h)*h+h;n=np.rint((hi-lo)/h).astype(int)+1;W=np.indices(tuple(n)).transpose(1,2,3,0)*h+lo
D=Path('../grid1000/partition16');D.mkdir(exist_ok=True,parents=True);np.savez_compressed(D/'global16.npz',origin=lo,step=h,sourceShape=n,mapped=W);print(lo,n)
