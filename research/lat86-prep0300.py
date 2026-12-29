"""Reconstruct 86-degree endpoint from existing exact native pack and three
small local recovery deltas plus prior continuation velocity. No second
duplicate source atlas or endpoint. Verify rendered F32 byte identity."""
from pathlib import Path
import numpy as np,sys,json,hashlib
from scipy.spatial.transform import Rotation
H=lambda b:hashlib.sha256(b).hexdigest();R=Path('research');p=Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/native-lat-field0200');meta=json.load(open(R/'20261230-0300/lat86-display0300.json'));m=json.load(open(p/'manifest.json'));S=.00555
def read(k):
 f=m['files'][k];b=(p/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('X');Y=read('Y');W=read('W');fi=read('pins');ow=read('owners');F=read('faces');idx=read('sourceIndex');C=np.zeros((8,3));T=X[fi].copy();rig=meta['rig']
for j,n in enumerate(['scapula','humerus']):
 b=rig[n];b0=m['bones90'][n];Ra=Rotation.from_quat(b['q']).as_matrix();R0=Rotation.from_quat(b0['q']).as_matrix();c=np.asarray(b0['rest'])/S;rest=np.asarray(b['rest'])/S;pos=np.asarray(b['p'])/S;pos0=np.asarray(b0['p'])/S;C[4*j]=Ra@(c-rest)+pos-pos0;C[4*j+1:4*j+4]=(Ra-R0).T;z=ow==j+1;T[z]=Rotation.from_quat(b['q']).apply(X[fi[z]]-rest)+pos
def sparse(k,t='velocity'):
 a=np.zeros_like(Y);a[read(k+'_index')]=read(k+'_'+t);return a
Z=Y+W@C+4*sparse('D');Z[fi]=T
bulk=np.zeros_like(Y);o=m['bulkOffset'];b=read('bulk');bulk[o:o+len(b)]=b
# tangent-linear extension at 87; 86 uses quad=8, local=5, ramp=1.96875.
Z=Z+sparse('r3','static')+4*sparse('r3')+8*sparse('e2')+8*sparse('e3')+4*sparse('r4')+1.96875*bulk+1.96875*sparse('e87')+1.96875*sparse('r5')+5*sparse('r6')+1.96875*sparse('r8')
p2=R/'20261230-0200';p3=R/'20261230-0230'
def delta(p,h):
 b=p.read_bytes();assert H(b)==h;return np.load(p)
q=delta(p2/'continuation86-ramp-delta0200.npz','bd10fe02fd4f4ea19a91ae9ede5d94e67568385f2c9a3e6df0eb75555db70888');Z[q['index']]+=.96875*q['velocity']
q=delta(p3/'local86-two-basis0230.npz','9127b4426344fa7b269121e12771d4427a824370d389d2045867faf7e8810ffc');Z[q['index']]+=q['coeff'][1]
# first-1/32 bump vanishes at 86. last reserve endpoint term exactly coeff0.
q=delta(p3/'rest86-reserve0230.npz','23970b832d7fc8071b0efeb959eb57fef24c7dd235486e6812803339c65e9888');Z[q['index']]+=q['coeff'][0]
out=read('sourceFloat32').copy();out[idx]=(Z*S).astype('<f4');assert H(out.tobytes())==meta['fullDisplaySHA'],(H(out.tobytes()),meta['fullDisplaySHA']);assert H(F.tobytes())==meta['facesSHA']
root=Path('/tmp/latvisual86-0300');root.mkdir(exist_ok=True);(root/'lat90.f32').write_bytes(out.tobytes());(root/'lat90.u32').write_bytes(F.tobytes());(root/'receipt.json').write_text(json.dumps(dict(kind='lat',vertices=len(out),faces=len(F),v='lat90.f32',f='lat90.u32',vSHA=H(out.tobytes()),fSHA=H(F.tobytes()),researchOnly=True)))
print('exact independent 86 F32',H(out.tobytes()),flush=True)
