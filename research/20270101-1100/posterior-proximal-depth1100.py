"""Independent exact encoded position reciprocal signed-depth audit at 135.
Forward includes all changed child vertices/edges/centroids; reciprocal
includes all neighbor vertices/edges/centroids in full posterior envelope.
Closed raw chart against all stock neighbors, exact upper/middle display
alternatives, and all 82 bones; no clinical/release conclusion."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util,re,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
S=.00555;G=Path('../grid1100');R=Path('/tmp/stock-midpoint0030');B=Path('../grid1030/prior-payload');H=lambda b:hashlib.sha256(b).hexdigest();tag=sys.argv[1];base='posterior-proximal-h3-base1030'
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
def rd(p,t,h):
 b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
def part(t,k):
 p=G/(t+'-parts');q=next(x for x in json.load(open(p/'receipt.json'))['rows']if x['id']==k);V=rd(p/f'{k}-decoded.bin','<f8',q['decodedSHA'])/S;F=rd(p/f'{k}-faces.bin','<u4',q['facesSHA']);X=rd(p/f'{k}-source-mm.bin','<f8',q['sourceMmSHA']);return p,q,V,F,X
p,rec,A,F,X=part(base,'v60DeltPost');_,_,Z,F1,X1=part(tag,'v60DeltPost');assert np.array_equal(F,F1)and np.array_equal(X,X1)
_,rm,M,MF,MX=part(base,'v60DeltMid');_,rm1,M1,MF1,MX1=part(tag,'v60DeltMid');assert rm['decodedSHA']==rm1['decodedSHA']
moved=np.any(A!=Z,axis=1);ii=np.flatnonzero(moved[F].any(1));assert len(ii)>0
def samples(V,F):
 I=np.unique(F);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);return np.vstack([V[I],V[E].mean(1),V[F].mean(1)])
P0=samples(A,F[ii]);P1=samples(Z,F[ii]);PX=samples(X,F[ii]);lo=np.minimum(A.min(0),Z.min(0))-1;hi=np.maximum(A.max(0),Z.max(0))+1
src=rd(p/'v60DeltPost-source-original.bin','<f8',rec['sourceWorldOrMmSHA']);S0=np.c_[-(src[:,0]+14),1.7/S+src[:,2]-1341,src[:,1]+72+.08/S];SF=rd(p/'v60DeltPost-source-faces.bin','<u4',rec['sourceFacesSHA'])
def metric(k,dir,a,b,f,g,reserve=None,fs=None,t=.005):
 r=0 if reserve is None else np.maximum(-reserve,0);u=np.maximum(-a,0)-r;v=np.maximum(-b,0)-r;unc0=(f!=0)&(abs(a)>1e-6);unc1=(g!=0)&(abs(b)>1e-6);uncs=np.zeros(len(a),bool)if fs is None else ((fs!=0)&(abs(reserve)>1e-6))
 return dict(neighbor=k,direction=dir,samples=len(a),worsened=int((v>np.maximum(u,t)+1e-6).sum()),newlyAdverse=int(((v>t)&(u<=t)).sum()),newUncertain=int((unc1&~unc0).sum()),priorUncertain=int(unc0.sum()),sourceUncertain=int(uncs.sum()),beforeAdverse=int((u>t).sum()),afterAdverse=int((v>t).sum()),maxExtraBeforeMm=float(u.max(initial=0)),maxExtraAfterMm=float(v.max(initial=0)),maxWorseningMm=float((v-np.maximum(u,t)).max(initial=0)))
sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones'];neigh=[('rawMid',M,MF,Rotation.identity(),np.zeros(3),np.zeros(3),True,False)]
for q in sr['source']:
 k=q['id']
 if k=='v60DeltPost':continue
 x=pose['files'][k];y=q['files']['faces'];V=rd(R/x['name'],'<f4',x['sha']).astype(float)/S;AF=rd(R/'reference'/y['name'],'<u4',y['sha'])
 neigh.append((k,V,AF,Rotation.identity(),np.zeros(3),np.zeros(3),False,False))
bm=json.load(open(B/'manifest.json'));assert bm['rig']['135']==rig
for k,mode in [('v59TrapUpper','lip100135'),('v59TrapMiddle','middle-clear135')]:
 q=next(x for x in bm['rows']if x['mode']==mode);V=(rd(B/q['hi'],'<f4',q['highSHA']).astype(float)+rd(B/q['lo'],'<f4',q['lowSHA']).astype(float))/S;AF=rd(B/q['f'],'<u4',q['facesSHA']);neigh.append((k+'-candidate',V,AF,Rotation.identity(),np.zeros(3),np.zeros(3),True,False))
ix={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
for name,fn in bones.items():
 f=Path('/tmp/atlas0530')/fn;assert H(f.read_bytes())==ix[f.stem]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(f));reader.Update();o=reader.GetOutput();a=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(a[:,0]+14),1.7/S+a[:,2]-1341,a[:,1]+72+.08/S];AF=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);q=rig.get(name);rot=Rotation.from_quat(q['q'])if q else Rotation.identity();bp=np.asarray(q['p'])/S if q else np.zeros(3);br=np.asarray(q['rest'])/S if q else np.zeros(3);neigh.append((name,V,AF,rot,bp,br,True,True))
rows=[];excluded=[]
with nd.Mesh(A,F)as U,nd.Mesh(Z,F)as W,nd.Mesh(S0,SF)as Orig:
 for k,V,AF,rot,bp,br,closed,bone in neigh:
  Y=rot.apply(V-br)+bp;threshold=.1 if bone else .005
  if np.any(Y.min(0)>hi)or np.any(Y.max(0)<lo):excluded.append(k);continue
  if closed:
   q0=rot.inv().apply(P0-bp)+br;q1=rot.inv().apply(P1-bp)+br;sel=(((q0>=V.min(0)-1)&(q0<=V.max(0)+1)).all(1)|((q1>=V.min(0)-1)&(q1<=V.max(0)+1)).all(1))
   if sel.any():
    with nd.Mesh(V,AF)as Mesh:
     a,_,_,fa,_=Mesh.query(q0[sel],threads=3);b,_,_,fb,_=Mesh.query(q1[sel],threads=3)
     if bone:d,_,_,fs,_=Mesh.query(PX[sel],threads=3)
     else:d=fs=None
    row=metric(k,'postToNeighbor',a,b,fa,fb,d,fs,threshold);rows.append(row);print(row,flush=True)
  tri=AF[((Y[AF].min(1)<=hi)&(Y[AF].max(1)>=lo)).all(1)];pt=samples(Y,tri);ps=samples(V,tri);sel=((pt>=lo)&(pt<=hi)).all(1)
  if sel.any():
   a,_,_,fa,_=U.query(pt[sel],threads=3);b,_,_,fb,_=W.query(pt[sel],threads=3)
   if bone:d,_,_,fs,_=Orig.query(ps[sel],threads=3)
   else:d=fs=None
   row=metric(k,'neighborToPost',a,b,fa,fb,d,fs,threshold);rows.append(row);print(row,flush=True)
out=dict(scope=__doc__,tag=tag,affectedFaces=len(ii),rows=rows,bboxExcluded=excluded,totals={k:sum(x[k]for x in rows)for k in ['samples','worsened','newlyAdverse','newUncertain','priorUncertain','sourceUncertain']},releaseReady=False);(G/(tag+'-encoded-depth.json')).write_text(json.dumps(out,indent=2));print(out['totals'])
