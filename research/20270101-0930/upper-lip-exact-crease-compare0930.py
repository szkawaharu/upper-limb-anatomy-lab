"""Independent exact-decoded same-source planar edge comparison across entire
new conforming upper mesh; earlier native visibility is localized source guide,
not a claim of candidate visibility before new native frames."""
from pathlib import Path
import numpy as np,json,hashlib,gzip
D=Path('../grid1400');G=Path('../grid0930');Q=Path('research/20270101-0930');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
def rd(t):
 p=D/(t+'-part');r=json.load(open(p/'receipt.json'))
 def a(k,dt,h,dim=3):b=(p/f'trap-{k}.bin').read_bytes();assert H(b)==r[h];return np.frombuffer(b,dt).reshape(-1,dim)
 return a('decoded','<f8','decodedSHA')/S,a('source-mm','<f8','sourceMmSHA'),a('faces','<u4','facesSHA'),a('parents','<u4','parentSHA',1).ravel(),r
base='upper-lip-h6-base0930';A,X,F,pa,r=rd(base);E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);ef=np.repeat(np.arange(len(F)),3);order=np.lexsort((E[:,1],E[:,0]));E=E[order];ef=ef[order];assert np.array_equal(E[::2],E[1::2]);edges=E[::2];adj=ef.reshape(-1,2);same=pa[adj[:,0]]==pa[adj[:,1]];edges=edges[same];adj=adj[same]
def ang(V):
 t=V[F];n=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);n/=np.linalg.norm(n,axis=1)[:,None];return np.rad2deg(np.arccos(np.clip(np.einsum('ij,ij->i',n[adj[:,0]],n[adj[:,1]]),-1,1)))
a0=ang(A);sx=ang(X);assert sx.max(initial=0)<1e-4
z=np.load('../grid0100/upper-lip-h6-base0930.npz');s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);lo=z['lo'];hi=lo+z['step']*(z['n']-1);inside=((X>=lo-1e-9)&(X<=hi+1e-9)).all(1);j,w=weights(np.clip(X,lo,hi),lo,z['n'],float(z['step']));moved=inside&(np.isin(j,z['free'])&(w>1e-12)).any(1)
target=np.asarray([x['sourceMidMm']for x in json.load(open(Q/'upper-lip-diagnosis0930.json'))['witnesses']]);mid=X[edges].mean(1);distance=np.linalg.norm(mid[:,None,:]-target[None,:,:],axis=-1).min(1)
mask=(distance<2.)&(a0>8)&moved[edges].any(1)&inside[F[adj[:,0]]].all(1)&inside[F[adj[:,1]]].all(1)
rows=[];b0=G/(base+'-stock-audit')
for t in ['upper-lip-h6-025-0930','upper-lip-h6-050-0930','upper-lip-h6-100-0930']:
 B,X1,F1,p1,sr=rd(t);assert np.array_equal(X,X1)and np.array_equal(F,F1)and np.array_equal(pa,p1);a=ang(B);d=a-a0;disp=np.linalg.norm(B-A,axis=1);n=G/(t+'-stock-audit');added=lost=unc=0;ss=json.load(open(n/'summary.json'));sb=json.load(open(b0/'summary.json'))
 for rr in ss['rows']:
  k=rr['key'];x=json.load(gzip.open(b0/(k+'-ledger.json.gz')));y=json.load(gzip.open(n/(k+'-ledger.json.gz')));U=set(map(tuple,x['pairs']));V=set(map(tuple,y['pairs']));added+=len(V-U);lost+=len(U-V);unc+=rr['unresolved']
 row=dict(mode=t,meshSHA=sr['decodedSHA'],allSameParentEdges=len(a),targetEdges=int(mask.sum()),meanTargetBefore=float(a0[mask].mean()),meanTargetAfter=float(a[mask].mean()),targetMaxBefore=float(a0[mask].max()),targetMaxAfter=float(a[mask].max()),targetMeanImprovementDeg=float((-d[mask]).mean()),targetWorsenedGT1=int((d[mask]>1).sum()),allOldCreasesWorsenedGT1=int(((d>1)&(a0>=10)).sum()),allThresholds={str(x):dict(before=int((a0>x).sum()),after=int((a>x).sum()),newly=int(((a0<=x)&(a>x)).sum()))for x in [20,30,45]},maxVertexShiftMm=float(disp.max()),movedVertices=int((disp>1e-10).sum()),parentContactsBefore=sb['external'],parentContactsAfter=ss['external'],newlyAddedParentPairs=added,removedParentPairs=lost,selfPairs=ss['internal'],unresolved=unc,releaseReady=False)
 rows.append(row);print(row,flush=True)
(Q/'upper-lip-exact-crease-comparison0930.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
