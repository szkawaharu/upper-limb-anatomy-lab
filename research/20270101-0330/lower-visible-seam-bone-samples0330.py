"""Fixed actual measured bone meshes near current lower trapezius guide
and source corresponding samples for exact signed reciprocal guards.
Source lower raw surface is closed; stock muscles remain exact triangle
pair guards only because their display meshes are open."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,sys,time,re
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid0330');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time();tag=sys.argv[1];angle=float(sys.argv[2]);P=D/(tag+'-part');q=json.load(open(P/'receipt.json'))
def rd(fn,t,h):b=(P/fn).read_bytes();assert H(b)==q[h];return np.frombuffer(b,t).reshape(-1,3)
X=rd('lower-source-original.bin','<f8','sourceAtlasSHA');X=np.c_[-(X[:,0]+14),1.7/S+X[:,2]-1341,X[:,1]+72+.08/S];F0=rd('lower-source-faces.bin','<u4','sourceFacesSHA');Y=rd('lower-decoded.bin','<f8','decodedSHA')/S;F=rd('lower-faces.bin','<u4','facesSHA')
guide=json.load(open(G/f'lower-visible-seam-guide-a{angle:g}-0330.json'));v=np.array([p['current']for p in guide['rows']]);pad=14.;lo=v.min(0)-pad;hi=v.max(0)+pad;data=[];meta=[]
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));ix={p['id']:p for p in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
rig=json.load(open('/tmp/stock-broad0300/receipt.json'));r=next(p['meta']['bones']for p in rig['poses']if p['angle']==angle)
for bone,fn in bones.items():
 f=Path('/tmp/atlas0530')/fn;assert H(f.read_bytes())==ix[fn[:-4]]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(f));reader.Update();o=reader.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);A=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];AF=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
 rb=r.get(bone);B=Rotation.from_quat(rb['q']).apply(A-np.array(rb['rest'])/S)+np.array(rb['p'])/S if rb else A
 ii=np.flatnonzero(((B[AF].min(1)<=hi)&(B[AF].max(1)>=lo)).all(1))
 if not len(ii):continue
 ids=np.unique(AF[ii]);E=np.unique(np.sort(AF[ii][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda v:np.vstack([v[ids],v[AF[ii]].mean(1),v[E].mean(1)]);u=sample(A);v=sample(B);keep=((v>=lo)&(v<=hi)).all(1);u=u[keep];v=v[keep]
 if not len(v):continue
 data.append((u,v,np.full(len(v),.1)));meta.append(dict(key=bone,points=len(v),thresholdMm=.1,sourceSampleSHA=H(u.tobytes()),poseSampleSHA=H(v.tobytes())));print(bone,len(v),flush=True)
RX=np.concatenate([x[0]for x in data]);RQ=np.concatenate([x[1]for x in data]);thr=np.concatenate([x[2]for x in data]);off=np.cumsum([0]+[len(x[0])for x in data])
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(X,F0)as M:ds,_,_,fs,_=M.query(RX,threads=4)
with nd.Mesh(Y,F)as M:d0,fi,bc,fl,_=M.query(RQ,threads=4)
reserve=np.maximum(-ds,0);a=np.maximum(-d0,0)-reserve;err=np.abs(np.linalg.norm(RQ-np.einsum('ij,ijk->ik',bc,Y[F[fi]]),axis=1)-np.abs(d0));assert err.max(initial=0)<1e-8
q0=dict(scope=__doc__,tag=tag,angle=angle,points=len(a),samples=meta,offsets=off.tolist(),sourceSampleSHA=H(RX.tobytes()),posedSampleSHA=H(RQ.tobytes()),moverBaseSHA=q['decodedSHA'],moverFaceSHA=q['facesSHA'],baselineAdverse=int((a>thr).sum()),uncertain=int(((fs!=0)|(fl!=0)).sum()),witnessResidualMm=float(err.max(initial=0)),releaseReady=False,seconds=time.time()-ts);name=G/f'lower-visible-seam-bone-samples-{angle:g}-0330';np.savez_compressed(str(name)+'.npz',X=RX,Q=RQ,reserve=reserve,d0=d0,face=fi,bary=bc,flag=fl,sourceFlag=fs,threshold=thr);Path(str(name)+'.json').write_text(json.dumps(q0,indent=2));print(q0['points'],q0['baselineAdverse'])
