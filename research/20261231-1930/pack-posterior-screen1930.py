"""Lossless field delta to accepted prior seed; regenerate positions from
immutable original raw atlas and checked barycentric interpolation.
Independent hashes verify field and position bytes after restoration.
No geometry acceptance merely for successful recovery."""
from pathlib import Path
import hashlib,json,sys,numpy as np,os
D=Path(os.environ.get('POSTERIOR_GRID_ROOT','../grid1400'));R=Path('research/20261231-1930');P=Path('../grid1500/deltoid-raw');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555
cmd,seed,tag=sys.argv[1:4];a=np.load(D/(seed+'.npz'));p=R/(tag+'-field-delta1930.npz');meta=R/(tag+'-recovery1930.json');keys=['lo','n','step','referenceRotation','pinHumerus','pinTrunk'];X=np.fromfile(P/'v60DeltPost-rest64.bin','<f8').reshape(-1,3)/S
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);j,w=weights(X,a['lo'],a['n'],float(a['step']))
def position(y):return (np.einsum('ij,ijk->ik',w,y[j])*S).astype('<f4')
if cmd=='pack':
 b=np.load(D/(tag+'.npz'));assert all(np.array_equal(a[k],b[k])for k in keys);Y=b['field'];ids=np.flatnonzero(np.any(a['field']!=Y,axis=1));assert not np.isin(ids,a['pinHumerus']).any();assert np.array_equal(position(Y),b['position'])
 np.savez_compressed(p,ids=ids,values=Y[ids]);q=dict(seed=seed,tag=tag,seedFieldSHA=H(a['field'].tobytes()),fieldSHA=H(Y.tobytes()),positionSHA=H(b['position'].tobytes()),originalFileSHA=H((D/(tag+'.npz')).read_bytes()),patchSHA=H(p.read_bytes()),rawSourceSHA=H((P/'v60DeltPost-rest64.bin').read_bytes()),nodes=len(ids),bytes=p.stat().st_size,releaseReady=False);meta.write_text(json.dumps(q,indent=2));print(q)
else:
 assert cmd=='restore';q=json.load(open(meta));assert q['seed']==seed and q['tag']==tag and H(a['field'].tobytes())==q['seedFieldSHA'] and H(p.read_bytes())==q['patchSHA'] and H((P/'v60DeltPost-rest64.bin').read_bytes())==q['rawSourceSHA'];b=np.load(p);Y=a['field'].copy();assert not np.isin(b['ids'],a['pinHumerus']).any();Y[b['ids']]=b['values'];v=position(Y);assert H(Y.tobytes())==q['fieldSHA']and H(v.tobytes())==q['positionSHA'];dest=D/(tag+'.npz')
 if dest.exists():
  old=np.load(dest);assert np.array_equal(old['field'],Y)and np.array_equal(old['position'],v)and all(np.array_equal(a[k],old[k])for k in keys)
 else:np.savez_compressed(dest,lo=a['lo'],n=a['n'],step=a['step'],field=Y,referenceRotation=a['referenceRotation'],position=v,pinHumerus=a['pinHumerus'],pinTrunk=a['pinTrunk'])
 print('restored exact chart',q['fieldSHA'], 'file matches original', H(dest.read_bytes())==q['originalFileSHA'])
