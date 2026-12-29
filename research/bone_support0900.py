"""Independent bone support feasibility/gradient diagnostic on prior rejected three-source candidate.
Never alters source positions or attachment masks; supports upcoming obstacle-aware optimization.
"""
from pathlib import Path as P
import numpy as np,json,hashlib,sys
from scipy.spatial.transform import Rotation,Slerp
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
import vtk
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
s=.00555;H=lambda b:hashlib.sha256(b).hexdigest();D=P('recovery1229-0730');O=P('recovery1229-0830');R=P('recovery1229-0900');data=[];A=P('recovery1229-0700/procedural');fr=next(x for x in json.load(open(A/'receipt.json'))['frames']if x['elev']==0)
for n in ['teresMinor','infraspinatus','posteriorDeltoid']:
 if n=='posteriorDeltoid':
  z=np.load(O/'map/posterior-full-source.npz');V=z['positionsMm'];F=z['faces'];Y=np.fromfile(O/'map/posterior-raw-core2-DQS-0.f32','<f4').reshape(-1,3).astype(float)/s;pin=z['origin']|z['insertion']
 else:
  z=np.load(D/f'{n}-source.npz');V=z['source'];F=z['faces'];Y=np.fromfile(D/f'0-{n}-harmonic-dqs.f32','<f4').reshape(-1,3).astype(float)/s;q=np.load(D/f'{n}-bindings.npz');pin=q['origin']|q['insertion']
 parts=[V.copy()]
 for v in ['boundary','volume20']:
  t=np.load(D/'tetra'/f'{v}-tets.npz' if n=='teresMinor' else P('recovery1229-0800/infra')/f'{v}-tets.npz' if n=='infraspinatus' else O/'tetra'/f'original-{v}-tets.npz');W=t['nodesMm'];I=t['tetBoundaryIndices'];idx=t['sourceBoundaryIndices'];assert np.array_equal(W[I],V[idx]);inter=np.setdiff1d(np.arange(len(W)),I);parts.append(W[inter])
  if 'surfaceOnlyIndices' in t.files:pin[t['surfaceOnlyIndices']]=True
 data.append({'name':n,'V':V,'F':F,'Y':Y,'W':np.concatenate(parts),'pin':pin})
from bone_obstacle0900 import BoneObstacle
AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');helper=P('recovery1229-0530/fixed_contact0530.py').read_text()
exec(compile(helper[helper.index('class Bone:'):helper.index('rows=[]')],'source bone helper','exec'))
out=R/'bonesupport';out.mkdir(parents=True,exist_ok=True);Cdir=R/'three'
receipt=json.load(open(Cdir/'receipt.json'));f=Cdir/'coupled-nodes.npz';assert H(f.read_bytes())==receipt['nodesSHA'];packed=np.load(f);X=packed['nodesMm'];Y=X.copy();W=np.concatenate([d['W']for d in data]);assert W.shape==X.shape
offset=0;allpin=np.zeros(len(X),bool)
for d in data:
 d['vid']=offset+np.arange(len(d['V']));offset+=len(d['W']);allpin[d['vid'][d['pin']]]=True
 raw=(Cdir/(d['name']+'-coupled-0.f32')).read_bytes();assert H(raw)==receipt['sourceSurfaces'][d['name']]['sha256'];q=np.frombuffer(raw,'<f4').reshape(-1,3).astype(float)/s
 assert np.array_equal(q,X[d['vid']]);assert np.array_equal(q[d['pin']],d['Y'][d['pin']])
 Y[d['vid']]=d['Y']
rig=fr['meta']['bones'];rows=[]
for d in data:
 for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:
  B=BoneObstacle(d,Bone(fn,rig[k]),rig[k],k);before=B.refresh(Y,1.,.5).copy();after=B.refresh(X,1.,.5).copy()
  # Independent analytic support energy gradient check on unchanged exact candidate.
  g=np.zeros_like(X);v=B.energy_grad(X,g,400.);u=np.random.default_rng(630).normal(size=X.shape);u[allpin]=0;u/=np.linalg.norm(u);h=1e-4
  vp=B.energy_grad(X+h*u,np.zeros_like(X),400.);vm=B.energy_grad(X-h*u,np.zeros_like(X),400.);fd=(vp-vm)/(2*h);ad=float((g*u).sum());assert abs(fd-ad)<1e-3*max(1.,abs(fd))
  if B.active is not None:
   a,b,n,_,_,_,sel=B.active;Q=np.einsum('nvi,nv->ni',X[a],b);pick=np.linspace(0,len(Q)-1,min(128,len(Q))).astype(int);q=Q[pick];normal=n[pick];eps=1e-4
   deriv=(B.bone.signed(q+eps*normal,True,margin=.6)-B.bone.signed(q-eps*normal,True,margin=.6))/(2*eps)
   gd={'sampleCount':len(pick),'min':float(deriv.min()),'median':float(np.median(deriv)),'over.9':int((deriv>.9).sum()),'nonpositive':int((deriv<=0).sum())}
  else:gd={'sampleCount':0}
  r={'beforeDQS':before,'candidate':after,'planeGradient':{'fd':fd,'analytic':ad,'absError':abs(fd-ad),'value':v},'signedDirectionalCheck':gd};rows.append(r);print('BONE_SUPPORT',json.dumps(r),flush=True);(out/'receipt.json').write_text(json.dumps({'scope':'Exact prior candidate bone support feasibility and gradients only; no source edits, no release','rows':rows,'releaseReady':False},indent=2))

