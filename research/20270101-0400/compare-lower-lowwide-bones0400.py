"""Same bone vertex/edge/centroid reciprocal signed-depth test for exact
raw vs source-conforming LOD at identical measured pose. Preserve
original raw source reserve, no anatomy/clinical assertion."""
from pathlib import Path
import json,sys,numpy as np,hashlib,re,importlib.util,vtk,time
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
G=Path('../grid0300');D=Path('../grid1400');P=Path('../grid0200/lower-raw');tag=sys.argv[1];angle=float(sys.argv[2]);S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
A=D/(tag+'-part');q=json.load(open(A/'receipt.json'));B=D/(sys.argv[3]+'-part');r=json.load(open(B/'receipt.json'))
def rd(p,m,fn,t,h):
 b=(p/fn).read_bytes();assert H(b)==m[h];return np.frombuffer(b,t).reshape(-1,3)
V0=rd(B,r,'lower-source-original.bin','<f8','sourceAtlasSHA');V0=np.c_[-(V0[:,0]+14),1.7/S+V0[:,2]-1341,V0[:,1]+72+.08/S];F0=rd(B,r,'lower-source-faces.bin','<u4','sourceFacesSHA')
X=rd(B,r,'lower-decoded.bin','<f8','decodedSHA')/S;XF=rd(B,r,'lower-faces.bin','<u4','facesSHA')
Y=rd(A,q,'lower-decoded.bin','<f8','decodedSHA')/S;YF=rd(A,q,'lower-faces.bin','<u4','facesSHA')
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));ix={x['id']:x for x in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
rig=json.load(open('/tmp/stock-lowwide0400/receipt.json'));rb=next(x['meta']['bones']for x in rig['poses']if x['angle']==angle)
lo=np.minimum(X.min(0),Y.min(0))-1.0;hi=np.maximum(X.max(0),Y.max(0))+1.0
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
out=[];witness=[]
with nd.Mesh(V0,F0)as S0,nd.Mesh(X,XF)as M0,nd.Mesh(Y,YF)as M1:
 for bone,fn in bones.items():
  f=Path('/tmp/atlas0530')/fn;assert H(f.read_bytes())==ix[fn[:-4]]['sha256'];read=vtk.vtkSTLReader();read.SetFileName(str(f));read.Update();o=read.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
  if bone in rb:
   s=rb[bone];Z=Rotation.from_quat(s['q']).apply(V-np.array(s['rest'])/S)+np.array(s['p'])/S
  else:Z=V
  ids=np.flatnonzero(((Z[F].min(1)<=hi)&(Z[F].max(1)>=lo)).all(1));row=dict(bone=bone,points=0,worsened=0,uncertain=0,rawAdverse=0,lodAdverse=0,improved=0,maxExtra=[0,0],maxWorsening=0)
  if len(ids):
   I=np.unique(F[ids]);E=np.unique(np.sort(F[ids][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda a:np.vstack([a[I],a[E].mean(1),a[F[ids]].mean(1)]);a=sample(V);b=sample(Z);m=((b>=lo)&(b<=hi)).all(1);a=a[m];b=b[m]
   if len(a):
    ds,_,_,f0,_=S0.query(a,threads=4);d0,_,_,f1,_=M0.query(b,threads=4);d1,fn,bc,f2,_=M1.query(b,threads=4)
    x=np.maximum(-d0,0)-np.maximum(-ds,0);y=np.maximum(-d1,0)-np.maximum(-ds,0);bad=y>np.maximum(x,.1)+1e-6;unc=((f0!=0)&(abs(ds)>1e-6))|((f1!=0)&(abs(d0)>1e-6))|((f2!=0)&(abs(d1)>1e-6))
    row.update(points=len(a),worsened=int(bad.sum()),uncertain=int(unc.sum()),rawAdverse=int((x>.1).sum()),lodAdverse=int((y>.1).sum()),improved=int((y<x-1e-6).sum()),maxExtra=[float(x.max(initial=0)),float(y.max(initial=0))],maxWorsening=float((y-np.maximum(x,.1)).max(initial=0)),samePosedDepthWithin1e6=int((abs(d1-d0)<=1e-6).sum()))
    for i in np.flatnonzero(bad|unc)[:30]:witness.append(dict(bone=bone,sourceBoneMm=a[i].tolist(),posedBoneMm=b[i].tolist(),before=float(x[i]),after=float(y[i]),lodFace=int(fn[i]),bary=bc[i].tolist()))
  out.append(row)
  if row['points']:print(row,flush=True)
rec=dict(scope=__doc__,tag=tag,rawDecodedSHA=r['decodedSHA'],lodDecodedSHA=q['decodedSHA'],bones=len(out),totals={k:sum(x[k]for x in out)for k in ['points','worsened','uncertain','rawAdverse','lodAdverse','improved']},rows=out,witnesses=witness,releaseReady=False,seconds=time.time()-ts);(G/(tag+'-bone-reciprocal0300.json')).write_text(json.dumps(rec,indent=2));print(rec['totals'],flush=True)
