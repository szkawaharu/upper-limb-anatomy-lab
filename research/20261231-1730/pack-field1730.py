"""Lossless changed-field recovery patch against a verified prior field.
Retain all unchanged chart, source weights and owner/nullspace metadata.
Position arrays may be independently regenerated from restored field;
compare field SHA, not zip serialization. Research only."""
from pathlib import Path
import numpy as np,json,hashlib,sys
D=Path('../grid1400');R=Path('research/20261231-1730');mode,base,tag=sys.argv[1:];H=lambda b:hashlib.sha256(b).hexdigest()
a=np.load(D/(base+'.npz'));path=R/(tag+'-delta1730.npz');rec=R/(tag+'-recovery1730.json');old=a['field']
if mode=='pack':
 z=np.load(D/(tag+'.npz'));new=z['field'];assert old.shape==new.shape
 for k in ['lo','n','step','referenceRotation','pinScapula','pinTrunk','pinClavicle','nullspaceBasis','sourceWeightSHA']:
  if k in a.files and k in z.files:assert np.array_equal(a[k],z[k]),k
 i=np.flatnonzero(np.any(old!=new,axis=1));np.savez_compressed(path,index=i.astype('<u4'),value=new[i]);q=dict(base=base,tag=tag,baseFieldSHA=H(old.tobytes()),fieldSHA=H(new.tobytes()),patchSHA=H(path.read_bytes()),changedNodes=len(i),nodes=len(old),releaseReady=False);rec.write_text(json.dumps(q,indent=2));print(q)
elif mode=='restore':
 q=json.load(open(rec));assert q['base']==base and q['tag']==tag and H(old.tobytes())==q['baseFieldSHA']and H(path.read_bytes())==q['patchSHA'];z=np.load(path);new=old.copy();new[z['index']]=z['value'];assert H(new.tobytes())==q['fieldSHA'];keys={k:a[k]for k in a.files if k not in ['field','position']};np.savez_compressed(D/(tag+'.npz'),field=new,**keys);print('restored',q['fieldSHA'])
else:raise SystemExit('pack or restore')
