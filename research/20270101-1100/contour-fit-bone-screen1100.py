"""Independent all-82-bone signed-depth screen of fresh exact encoded
mid/post common chart. Source overlap reserve retained. Both directions,
vertices/edge-midpoints/centroids; not a continuous contact certificate."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util,re,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
S=.00555;D=Path('../grid1400');G=Path('../grid1100');R=Path('/tmp/stock-midpoint0030');H=lambda b:hashlib.sha256(b).hexdigest();tag='shared-contour-sourcefit1100';P=D/(tag+'-parts');rec=json.load(open(P/'receipt.json'));assert rec['allShapeAndOwnersPassed']
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
def rd(p,t,h):
 b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
def samples(V,F):
 I=np.unique(F);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);return np.vstack([V[I],V[E].mean(1),V[F].mean(1)])
def metrics(k,bone,direction,a,fa,s,fs):
 ex=np.maximum(-a,0)-np.maximum(-s,0);unc=((fa!=0)&(abs(a)>1e-6))|((fs!=0)&(abs(s)>1e-6));return dict(muscle=k,bone=bone,direction=direction,samples=len(a),aboveP1=int((ex>.1).sum()),uncertain=int(unc.sum()),maxExtraMm=float(ex.max(initial=0)),maxPenetrationMm=float(np.maximum(-a,0).max(initial=0)))
sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones']
ix={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
neigh=[]
for name,fn in bones.items():
 f=Path('/tmp/atlas0530')/fn;assert H(f.read_bytes())==ix[f.stem]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(f));reader.Update();o=reader.GetOutput();a=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(a[:,0]+14),1.7/S+a[:,2]-1341,a[:,1]+72+.08/S];F=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);q=rig.get(name);rot=Rotation.from_quat(q['q'])if q else Rotation.identity();bp=np.asarray(q['p'])/S if q else np.zeros(3);br=np.asarray(q['rest'])/S if q else np.zeros(3);neigh.append((name,V,F,rot,bp,br))
rows=[];excluded=[]
for r in rec['rows']:
 k=r['id'];V=rd(P/f'{k}-decoded.bin','<f8',r['decodedSHA'])/S;F=rd(P/f'{k}-faces.bin','<u4',r['facesSHA']);X=rd(P/f'{k}-source-mm.bin','<f8',r['sourceMmSHA']);O=rd(P/f'{k}-source-original.bin','<f8',r['sourceWorldOrMmSHA']);O=np.c_[-(O[:,0]+14),1.7/S+O[:,2]-1341,O[:,1]+72+.08/S];OF=rd(P/f'{k}-source-faces.bin','<u4',r['sourceFacesSHA']);A=samples(V,F);SX=samples(X,F);lo=V.min(0)-1;hi=V.max(0)+1
 with nd.Mesh(V,F)as M,nd.Mesh(O,OF)as Orig:
  for bone,B,BF,rot,bp,br in neigh:
   Z=rot.apply(B-br)+bp
   if np.any(Z.min(0)>hi)or np.any(Z.max(0)<lo):excluded.append((k,bone));continue
   Q=rot.inv().apply(A-bp)+br;sel=((Q>=B.min(0)-1)&(Q<=B.max(0)+1)).all(1)
   if sel.any():
    with nd.Mesh(B,BF)as BM:a,_,_,fa,_=BM.query(Q[sel],threads=3);ds,_,_,fs,_=BM.query(SX[sel],threads=3)
    row=metrics(k,bone,'muscleToBone',a,fa,ds,fs);rows.append(row);print(row,flush=True)
   K=BF[((Z[BF].min(1)<=hi)&(Z[BF].max(1)>=lo)).all(1)];Q0=samples(Z,K);QS=samples(B,K);sel=((Q0>=lo)&(Q0<=hi)).all(1)
   if sel.any():
    a,_,_,fa,_=M.query(Q0[sel],threads=3);ds,_,_,fs,_=Orig.query(QS[sel],threads=3);row=metrics(k,bone,'boneToMuscle',a,fa,ds,fs);rows.append(row);print(row,flush=True)
q=dict(scope=__doc__,tag=tag,rows=rows,excluded=excluded,totals={k:sum(x[k]for x in rows)for k in ['samples','aboveP1','uncertain']},releaseReady=False);(G/(tag+'-bone-screen.json')).write_text(json.dumps(q,indent=2));print(q['totals'],flush=True)
