"""High135/171 same inherited owner H24 parent (existing identical
clavicle rig), tested separate full-height H6 132 correction.
Original owner positions and source topology kept, no path claim."""
from pathlib import Path
s=Path('research/20261231-1800/upper132-local-base1800.py').read_text().replace('trap-intermediate-132-1500','trap-ambient-h24-p001-w0-boneguard-neighbor').replace("tag='upper132-local-h6-1800'","tag='upper135-local-h6-1800'").replace('upper132-local-h6-base-rational1800','upper135-local-h6-base-rational1800').replace('upper132-local-h6-base-receipt1800','upper135-local-h6-base-receipt1800')
exec(compile(s,'upper135-transfer-base','exec'))
G=Path('../grid1800');a=np.load(G/'upper135-local-h6-1800.npz');b=np.load(G/'upper132-local-h6-1800-bonecontact1800.npz');assert np.array_equal(a['fixed'],b['fixed'])and np.array_equal(a['free'],b['free'])and np.array_equal(a['lo'],b['lo'])and np.array_equal(a['n'],b['n'])
Y=a['field']+b['field']-b['base'];Y[a['fixed']]=a['field'][a['fixed']];assert np.array_equal(Y[a['fixed']],a['field'][a['fixed']]);keys={k:a[k]for k in a.files if k!='field'};np.savez_compressed(G/'upper135-local-h6-transfer1800.npz',field=Y,**keys);print('upper135 transfer field',H(Y.tobytes()))
