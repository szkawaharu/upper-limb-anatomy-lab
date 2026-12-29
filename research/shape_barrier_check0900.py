from pathlib import Path as P
import numpy as np,json,hashlib
from surface_shape_barrier0900 import SurfaceShapeBarrier
D=P('recovery1229-0730');O=P('recovery1229-0830');R=P('recovery1229-0900');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest();receipt=json.load(open(R/'three/receipt.json'));rows=[]
for n in ['teresMinor','infraspinatus','posteriorDeltoid']:
 if n=='posteriorDeltoid':
  z=np.load(O/'map/posterior-full-source.npz');V=z['positionsMm'];F=z['faces'];pin=z['origin']|z['insertion'];Y=np.fromfile(O/'map/posterior-raw-core2-DQS-0.f32','<f4').reshape(-1,3).astype(float)/s;sheet=np.zeros(len(F),bool);t=np.load(O/'tetra/original-boundary-tets.npz');sheet[t['surfaceOnlyFaces']]=True;pin[t['surfaceOnlyIndices']]=True
 else:
  z=np.load(D/f'{n}-source.npz');V=z['source'];F=z['faces'];q=np.load(D/f'{n}-bindings.npz');pin=q['origin']|q['insertion'];Y=np.fromfile(D/f'0-{n}-harmonic-dqs.f32','<f4').reshape(-1,3).astype(float)/s;sheet=np.zeros(len(F),bool)
 raw=(R/'three'/f'{n}-coupled-0.f32').read_bytes();assert H(raw)==receipt['sourceSurfaces'][n]['sha256'];C=np.frombuffer(raw,'<f4').reshape(-1,3).astype(float)/s;assert np.array_equal(C[pin],Y[pin])
 S=SurfaceShapeBarrier({'V':V,'F':F,'vid':np.arange(len(V))},sheet)
 for label,X in [('source',V),('DQS0',Y),('coupled0',C)]:
  g=np.zeros_like(X);val=S.energy_grad(X,g);d=np.random.default_rng(102).normal(size=X.shape);d[pin]=0;d/=np.linalg.norm(d);h=1e-5
  fd=(S.energy_grad(X+h*d,np.zeros_like(X))-S.energy_grad(X-h*d,np.zeros_like(X)))/(2*h);ad=float((g*d).sum());assert abs(fd-ad)<1e-4*max(1.,abs(fd))
  r={'name':n,'candidate':label,'energy':val,'fd':fd,'analytic':ad,'absError':abs(fd-ad),'materialFaces':len(S.F),'surfaceOnlyFaces':int(sheet.sum())};rows.append(r);print(json.dumps(r),flush=True)
(R/'shape-barrier-check.json').write_text(json.dumps({'scope':'Exact prior surface penalty gradient verification; no source modifications, not accepted candidate','rows':rows,'releaseReady':False},indent=2))
