"""Exact all-source common-chart partition (no group-specific maps).
Reuse independently verified source polygon partition routine with new
lattice origin, step, and shape, retaining all original source faces."""
from pathlib import Path
import hashlib,json,numpy as np,sys
h=float(sys.argv[1]);ph=np.array(list(map(int,sys.argv[2])))*h/2;P=Path('/tmp/native-lat-field0200');r=json.load(open(P/'manifest.json'))['files']['sourceFloat32'];b=(P/r['file']).read_bytes();assert hashlib.sha256(b).hexdigest()==r['sha256'];X=np.frombuffer(b,r['dtype']).reshape(r['shape']).astype(float)/.00555
lo=np.floor((X.min(0)-ph)/h)*h+ph-h;hi=np.ceil((X.max(0)-ph)/h)*h+ph+h;n=np.rint((hi-lo)/h).astype(int)+1;W=np.indices(tuple(n)).transpose(1,2,3,0)*h+lo
d=Path(f'../grid1200/partition-h{h:g}-p{sys.argv[2]}');d.mkdir(exist_ok=True,parents=True);np.savez_compressed(d/'global.npz',origin=lo,step=h,sourceShape=n,mapped=W)
src=Path('research/20261231-1000/partition16-1000.py').read_text().replace("D=Path('../grid1000/partition16')","D=target").replace("stem='component-source-partition16-1000'","stem='common-source-partition1200'")
sys.argv=[sys.argv[0],'global.npz'];exec(compile(src,'exact-global-source-partition','exec'),{'target':d})
