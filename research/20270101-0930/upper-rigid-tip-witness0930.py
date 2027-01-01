"""Distinguish fixed-owner attachment rim from free-region deformation at
observed upper-trapezius tip. Compare same source pixel points to the
original clavicle surface and rigid measured135 transform. Original model
owner masks are not anatomical/histological proof; no ownership changes."""
from pathlib import Path
import json,numpy as np,hashlib,importlib.util,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
P=Path('../grid1400/upper-contact-h3-bidirectional-b0130-part');C=Path('../grid0930');D=Path('research/20270101-0930');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(P/'receipt.json'))
def rd(k,dt,sha,dim=3):
 b=(P/('trap-'+k+'.bin')).read_bytes();assert H(b)==r[sha];return np.frombuffer(b,dt).reshape(-1,dim)
X=rd('source-mm','<f8','sourceMmSHA');Y=rd('decoded','<f8','decodedSHA')/S;F=rd('faces','<u4','facesSHA');pa=rd('parents','<u4','parentSHA',1).ravel();F0=rd('source-faces','<u4','sourceFacesSHA');owners=np.fromfile('../grid1400/trap/trap-owner.u8','u1')
m=json.load(open(C/'d3/manifest.json'));rig=m['rig']['135']['clavicle'];rot=Rotation.from_quat(rig['q']);a=np.array(rig['rest'])/S;b=np.array(rig['p'])/S
raw_ids=np.flatnonzero(owners==2);rigid_original_error=np.linalg.norm(rot.apply(X[raw_ids]-a)+b-Y[raw_ids],axis=1);print('owner2 original rigid error max',float(rigid_original_error.max()),flush=True)
atlas={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};file=Path('/tmp/atlas0530/FMA13322.stl');assert H(file.read_bytes())==atlas[file.stem]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(file));reader.Update();o=reader.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];BF=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
data=np.load(C/'upper-new-visible0930.npz')['rows'];rows=[];witness=[]
for yaw in [0,315]:
 z=data[data[:,0]==yaw];sel=(z[:,2]>=np.quantile(z[:,2],.95))&(z[:,8]>0);z=z[sel];child=z[:,4].astype(int);w=z[:,5:8];src=np.einsum('ij,ijk->ik',w,X[F[child]]);posed=np.einsum('ij,ijk->ik',w,Y[F[child]]);pred=rot.apply(src-a)+b;err=np.linalg.norm(pred-posed,axis=1);c=owners[F0[pa[child]]];allOwner=(c==2).all(1)
 with nd.Mesh(V,BF)as M:ds,fi,bc,fs,_=M.query(src,threads=2);dp,_,_,fp,_=M.query(rot.inv().apply(posed-b)+a,threads=2)
 row=dict(yaw=yaw,pixels=len(z),allOriginalClavicleOwnerParentPixels=int(allOwner.sum()),mixedPixels=int((~allOwner).sum()),rigidErrorMmQuantiles=np.quantile(err,[0,.5,.95,1]).tolist(),rigidErrorOwnerMaxMm=float(err[allOwner].max(initial=0)),sourceSignedDistanceMmQuantiles=np.quantile(ds,[0,.25,.5,.75,1]).tolist(),actualSignedDistanceMmQuantiles=np.quantile(dp,[0,.25,.5,.75,1]).tolist(),maxDistanceChangeMm=float(abs(dp-ds).max()),maxOwnerDistanceChangeMm=float(abs(dp[allOwner]-ds[allOwner]).max(initial=0)),uncertain=int((((fs!=0)&(abs(ds)>1e-6))|((fp!=0)&(abs(dp)>1e-6))).sum()))
 rows.append(row);print(row,flush=True)
 for i in range(len(z)):
  witness.append(dict(yaw=yaw,pixel=z[i,2:4].astype(int).tolist(),source=src[i].tolist(),posed=posed[i].tolist(),sourceParent=int(pa[child[i]]),sourceOwnerCodes=c[i].tolist(),rigidErrorMm=float(err[i]),sourceSignedDistanceMm=float(ds[i]),actualSignedDistanceMm=float(dp[i])))
(D/'upper-rigid-tip-witness0930.json').write_text(json.dumps({'scope':__doc__,'rawOwner2Count':len(raw_ids),'rawOwner2RigidErrorMaxMm':float(rigid_original_error.max()),'rows':rows,'witnesses':witness,'releaseReady':False},indent=2))
