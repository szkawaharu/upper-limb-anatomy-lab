"""Conservative swept relative native lat/serratus triangle diagnostic on
linear chords between 33 exact F32 samples (not actual nonlinear path).
Common separating axis must separate both interval endpoints; otherwise
subdivide. Candidate unresolved where prior is separated stays unresolved."""
from pathlib import Path
import numpy as np,json,hashlib,time,sys
from scipy.spatial import cKDTree
import vtk
R=Path('research');D=Path('../../work0930/results');P=D/'temporal-area-knots';H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);EPS=1e-7;S=.00555
p=Path('/tmp/native-lat-field0200');m=json.load(open(p/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(p/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
F=rd('faces').astype(int);nlat=len(rd('sourceFloat32'));q=np.load('../results/serratus-native-repaired-870700.npz');G=q['faces'].astype(int)+nlat
s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('# Independent tiny brute-force')],'source SAT helper','exec'))
v=json.load(open(D/'guard-temporal-area-full0930.json'))['rows'];A=[];B=[]
for r in v:
 a=np.fromfile(P/f"base-{r['angle']:g}.f32",'<f4').reshape(-1,3);b=np.fromfile(P/f"candidate-{r['angle']:g}.f32",'<f4').reshape(-1,3);assert H(a.tobytes())==r['baseSHA'] and H(b.tobytes())==r['candidateSHA'];A.append(a.astype(float)/S);B.append(b.astype(float)/S)
def plane(a,b,c,d):
 # a,b are endpoints of first triangle; c,d second. Use axes from
 # intermediate triangles. Translate all endpoints to shared local origin.
 am=(a+b)*.5;bm=(c+d)*.5;origin=am[:,:1];a=a-origin;b=b-origin;c=c-origin;d=d-origin;am=am-origin;bm=bm-origin
 ea=am[:,[1,2,0]]-am;eb=bm[:,[1,2,0]]-bm;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);axes=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],1);ln=N(axes);ax=axes/np.maximum(ln[:,:,None],1e-30)
 pa=np.einsum('nvi,nki->nkv',a,ax);pb=np.einsum('nvi,nki->nkv',b,ax);pc=np.einsum('nvi,nki->nkv',c,ax);pd=np.einsum('nvi,nki->nkv',d,ax)
 u=np.minimum(pa.min(2)-pc.max(2),pb.min(2)-pd.max(2));w=np.minimum(pc.min(2)-pa.max(2),pd.min(2)-pb.max(2));gap=np.maximum(u,w);gap[ln<1e-10]=-np.inf
 return gap.max(1)>EPS
def cert(a,b,c,d,depth=8):
 out=np.ones(len(a),bool);stack=[(np.arange(len(a)),a,b,c,d,0)]
 while stack:
  ix,a,b,c,d,k=stack.pop()
  live=out[ix];ix=ix[live];a=a[live];b=b[live];c=c[live];d=d[live]
  if not len(ix):continue
  # Candidate unresolved if the midpoint itself is not strictly separated.
  # This is only a conservative *potential* contact, not proof.
  good=plane(a,b,c,d);ix=ix[~good];a=a[~good];b=b[~good];c=c[~good];d=d[~good]
  if not len(ix):continue
  am=(a+b)*.5;bm=(c+d)*.5
  fail=(sat(am,bm)<=EPS)|(k==depth)
  out[ix[fail]]=False;ix=ix[~fail];a=a[~fail];b=b[~fail];c=c[~fail];d=d[~fail];am=am[~fail];bm=bm[~fail]
  if len(ix):stack.append((ix,am,b,bm,d,k+1));stack.append((ix,a,am,c,bm,k+1))
 return out
# Analytic known trajectories: moving crossing, parallel separated
a=np.array([[[0.,0,0],[1,0,0],[0,1,0]]]);b=a.copy();c=a+np.array([0,0,1]);d=a+np.array([0,0,-1]);assert not cert(a,b,c,d)[0] and cert(a,b,c,c)[0]
rows=[]
for t in range(len(v)-1):
 x0,x1=A[t:t+2];y0,y1=B[t:t+2];changed=np.any(x0!=y0,1)|np.any(x1!=y1,1);cf=np.any(changed[F],1);cg=np.any(changed[G],1)
 af=y0[F];bf=y1[F];ag=y0[G];bg=y1[G];sweptF=np.concatenate([af,bf],1);sweptG=np.concatenate([ag,bg],1);total=0;unres=0;new=[];existing=0
 for i,j in broad(sweptF,sweptG):
  keep=cf[i]|cg[j];i=i[keep];j=j[keep];total+=len(i)
  for q0 in range(0,len(i),2500):
   ii=i[q0:q0+2500];jj=j[q0:q0+2500];ok=cert(af[ii],bf[ii],ag[jj],bg[jj]);ii=ii[~ok];jj=jj[~ok];unres+=len(ii)
   if not len(ii):continue
   old=cert(x0[F[ii]],x1[F[ii]],x0[G[jj]],x1[G[jj]])
   existing+=int((~old).sum());new.extend(zip(ii[old].tolist(),jj[old].tolist()))
 r={'from':v[t]['angle'],'to':v[t+1]['angle'],'changedFacesLat':int(cf.sum()),'changedFacesSerr':int(cg.sum()),'sweptCandidates':total,'candidateUnresolved':unres,'priorAlsoUnresolved':existing,'newUnresolved':len(new),'newPairs':new};rows.append(r);print({k:w for k,w in r.items()if k!='newPairs'},flush=True)
 (D/'guard-area-chord-contact0930.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
