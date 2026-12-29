"""Deterministic 86–87 exact chart reconstruction (durable prior deltas);
local p90 bone correction replay. Fixed supports and seam unchanged."""
from pathlib import Path
import json,zlib,base64,hashlib,numpy as np
from scipy.spatial.transform import Rotation
H=lambda b:hashlib.sha256(b).hexdigest();N=lambda a:np.linalg.norm(a,axis=-1);S=.00555;R=Path('research');p=Path('/tmp/native-lat-field0200')
def proof(which,name):
 q=json.loads((R/f'20261230-{which}/proof{which}.json').read_text());f=next(x for x in q['files']if x['name']==name);b=zlib.decompress(base64.b64decode(f['data']));assert H(b)==f['sha'];return json.loads(b)
m=json.load(open(p/'manifest.json'))
def read(k):
 f=m['files'][k];b=(p/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('X');Y=read('Y');W=read('W').copy();fi=read('pins');ow=read('owners');idx=read('sourceIndex');Ffull=read('faces')
rigs={r['elev']:r['bones']for r in proof('0200','p85-90-native0200.json')['rows']};assert len(rigs)==161
old=proof('0230','combined86-0230.json');expected={r['angle']:r for r in old['rows']}
def sparse(k,t='velocity'):
 a=np.zeros_like(Y);a[read(k+'_index')]=read(k+'_'+t);return a
D=sparse('D');U=sparse('r3','static');V=sparse('r3');E2=sparse('e2');E3=sparse('e3');V4=sparse('r4');V5=sparse('e87');V6=sparse('r5');V7=sparse('r6');V8=sparse('r8')
bulk=np.zeros_like(Y);o=m['bulkOffset'];b=read('bulk');bulk[o:o+len(b)]=b
def delta(file,sha,key):
 b=file.read_bytes();assert H(b)==sha;d=np.load(file);a=np.zeros_like(Y);a[d['index']]=d[key];return a
p2=R/'20261230-0200';p3=R/'20261230-0230'
D86=delta(p2/'continuation86-ramp-delta0200.npz','bd10fe02fd4f4ea19a91ae9ede5d94e67568385f2c9a3e6df0eb75555db70888','velocity')
def coeff(file,sha):
 z=file.read_bytes();assert H(z)==sha;q=np.load(file);a=np.zeros_like(Y);b=np.zeros_like(Y);a[q['index']]=q['coeff'][0];b[q['index']]=q['coeff'][1];return a,b
A,B1=coeff(p3/'local86-two-basis0230.npz','9127b4426344fa7b269121e12771d4427a824370d389d2045867faf7e8810ffc')
K0,K1=coeff(p3/'near86-bump0230.npz','031b27446473bc0bee56af9c989cec861cea7d54c20d3f15aee7a0dad60cb91e')
J0,J1=coeff(p3/'rest86-reserve0230.npz','23970b832d7fc8071b0efeb959eb57fef24c7dd235486e6812803339c65e9888')
B=np.zeros((len(fi),8))
for j,n in enumerate(('scapula','humerus')):
 b=rigs[90][n];c=np.asarray(b['rest'])/S;mask=ow==j+1;B[mask,4*j]=1;B[mask,4*j+1:4*j+4]=X[fi[mask]]-c
assert np.max(abs(W[fi]-B))<1e-7;W[fi]=B
for a in [D,U,V,E2,E3,V4,bulk,V5,V6,V7,V8,D86,A,B1,K0,K1,J0,J1]:assert not a[fi].any()
tau=.0625
def local(a):return max(0.,87.5-a)**2*4 if a>=87 else 1+4*(87-a)
def quad(a):return max(0.,89-a)**2 if a>=87 else 4+4*(87-a)
def c86(a):
 t=max(0.,87-a);return t*t/(2*tau) if t<=tau else t-tau/2
def near(a):
 t=max(0.,87-a);tt=.0078125;z=t*t/(2*tt) if t<=tt else t-tt/2;return z*(1-t)**2
def terminal(a):return max(0.,87-a)**2
def restbasis(a):
 t=max(0.,86.96875-a)/.96875;return t*t,t*t*(1-t)
def bump(a):
 x=max(0.,min(1.,32*(87-a)));z=16*x*x*(1-x)*(1-x);return z,z*(2*x-1)
def ramp(a):
 t=max(0.,88-a);return t*t/(2*tau) if t<=tau else t-tau/2
def point(a):
 C=np.zeros((8,3));T=X[fi].copy()
 for j,n in enumerate(('scapula','humerus')):
  b=rigs[a][n];b0=rigs[90][n];c=np.asarray(b0['rest'])/S;Ra=Rotation.from_quat(b['q']).as_matrix();R0=Rotation.from_quat(b0['q']).as_matrix();rest=np.asarray(b['rest'])/S;pos=np.asarray(b['p'])/S;pos0=np.asarray(b0['p'])/S;C[4*j]=Ra@(c-rest)+pos-pos0;C[4*j+1:4*j+4]=(Ra-R0).T;z=ow==j+1;T[z]=Rotation.from_quat(b['q']).apply(X[fi[z]]-rest)+pos
 Z=Y+W@C+(90-a)*D;assert float(N(Z[fi]-T).max())<1e-8;Z[fi]=T
 return Z+U+(90-a)*V+quad(a)*E2+quad(a)*E3+(90-a)*V4+ramp(a)*bulk+ramp(a)*V5+ramp(a)*V6+local(a)*V7+ramp(a)*V8+c86(a)*D86+near(a)*A+terminal(a)*B1+bump(a)[0]*K0+bump(a)[1]*K1+restbasis(a)[0]*J0+restbasis(a)[1]*J1
def f32(x):return (x*S).astype('<f4').astype(float)/S
def hash32(z):return H((z*S).astype('<f4').tobytes())
angles=[86+i/32 for i in range(33)]
for a in angles:assert hash32(point(a))==expected[a]['sha'],(a,hash32(point(a)),expected[a]['sha'])
print('all 33 original knots exactly match prior source F32',flush=True)
# Fixed seam and owner constraints, no new pin modification.
source=np.load(R/'20261229-2330/native-lat-source2330.npz');labels=source['labels'];assert np.array_equal(source['F'],Ffull)
chart=0;chartIdx=np.flatnonzero(labels==chart);k=len(chartIdx);assert np.array_equal(idx[:k],chartIdx)
F=np.searchsorted(chartIdx,Ffull[(labels[Ffull]==0).all(1)]);assert len(F)==101232
gix=np.array([340,350]);ix=np.searchsorted(chartIdx,gix);assert np.array_equal(chartIdx[ix],gix) and not np.isin(ix,fi).any()
support=json.load(open(R/'20261229-2330/native-source-supports2330.json'));assert not np.isin(ix,support['coincidentSourceCoordinates']['0']).any()

# Prior exact late-bone repair is durable; use only that exact array
# and native source 86/87 anchors. Do not recalculate or retune.
late=R/'20261230-0330/lat86-late-delta0330.npz';assert H(late.read_bytes())=='0219fc5b1d2c08c8a6b82241d90bbbf6f7b7c44d4d6a5a3abb533f8d3663ecbe';z=np.load(late);C=np.zeros_like(Y);C[z['index']]=z['velocity'];assert not C[fi].any()
def corrected(a):return point(a)+max(0.,86.75-a)**2/.75**2*C

quarter=json.load(open('../results/rig85-90-quarter0630.json'));assert quarter['signature']=='fnv1a32-6fa804f7'
for r in quarter['rows']:
 a=r['elev'];b=r['bones']
 if a in rigs:
  old=rigs[a];dif=max(abs(x-y)for n in old for k in ['q','p','rest']for x,y in zip(old[n][k],b[n][k]));assert dif<1e-12,(a,dif)
 else:rigs[a]=b
rr=json.load(open('../results/lat-lower-native0630.json'));out=Path('/tmp/native-lat-lower0630');frames=[]
for r in rr['rows']:
 b=(out/r['file']).read_bytes();assert H(b)==r['sha'];frames.append(np.frombuffer(b,'<f4').reshape(-1,3))
res={'scope':'Exact archived lower native lat analytic field sampled at all 96 quarter poses, compare against exact 33 lower node chords. No full nonlinear proof.','rows':[],'releaseReady':False}
for i in range(32):
 a=frames[i].astype(float);b=frames[i+1].astype(float);mx=0.
 for j in (1,2,3):
  t=j/4;ang=86+(i+t)/32;v=read('sourceFloat32').copy();v[idx]=(corrected(ang)*S).astype('<f4');q=N((v.astype(float)-((1-t)*a+t*b))/S);mx=max(mx,float(q.max()))
 res['rows'].append({'start':86+i/32,'end':86+(i+1)/32,'maxDeviationMm':mx})
res['maximumDeviationMm']=max(r['maxDeviationMm']for r in res['rows']);res['quarterPoses']=96;Path('../results/lat-lower-quarter0630.json').write_text(json.dumps(res,indent=2));print(res['maximumDeviationMm'])
