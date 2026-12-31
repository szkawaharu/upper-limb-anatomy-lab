"""Lossless field delta from reproduced rigid source-motion seed.
No repository mesh copies or hidden data. Exact field hash verified."""
from pathlib import Path
import numpy as np,json,hashlib,sys
D=Path('../grid1400');R=Path('research/20261231-1700');H=lambda b:hashlib.sha256(b).hexdigest();tag='major-rigid0.1-a105-h4-1700-contactguard1700';base='major-rigid0.1-a105-h4-1700';a=np.load(D/(base+'.npz'));path=R/(tag+'-patch.npz');rec=R/(tag+'-recovery.json')
if sys.argv[1]=='pack':
 z=np.load(D/(tag+'.npz'));old=a['field'];new=z['field'];i=np.flatnonzero(np.any(old!=new,axis=1));np.savez_compressed(path,index=i.astype('<u4'),value=new[i],lo=z['lo'],n=z['n'],step=z['step'],referenceRotation=z['referenceRotation'],sourceWeightSHA=z['sourceWeightSHA']);o=dict(base=base,baseFieldSHA=H(old.tobytes()),fieldSHA=H(new.tobytes()),patchSHA=H(path.read_bytes()),changedNodes=len(i),nodes=len(old),releaseReady=False);rec.write_text(json.dumps(o,indent=2));print(o)
elif sys.argv[1]=='restore':
 r=json.load(open(rec));assert H(a['field'].tobytes())==r['baseFieldSHA']and H(path.read_bytes())==r['patchSHA'];z=np.load(path);u=a['field'].copy();u[z['index']]=z['value'];assert H(u.tobytes())==r['fieldSHA'];np.savez_compressed(D/(tag+'.npz'),lo=z['lo'],n=z['n'],step=z['step'],referenceRotation=z['referenceRotation'],field=u,pinTrunk=np.empty(0,int),pinScapula=np.empty(0,int),sourceWeightSHA=z['sourceWeightSHA']);print('restored',r['fieldSHA'])
else:raise SystemExit('pack or restore')
