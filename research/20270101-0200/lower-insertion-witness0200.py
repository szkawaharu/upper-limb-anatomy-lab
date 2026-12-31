"""Audit inherited proxy and true source surface separation; this is not
a segmented attachment footprint. No weights or pin identities changed."""
from pathlib import Path
import json,numpy as np,hashlib,importlib.util,vtk
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid0200');P=G/'lower-raw';R=G/'lower-raw-rig';k='v59TrapLower';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
raw=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);parent=np.fromfile(P/(k+'-parent.bin'),'<u4');sr=json.load(open(R/'receipt.json'));attr=json.load(open(G/'lower-raw-attributes0200.json'))
w0=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');w=w0[parent].astype(float)
def dist(v,p,q):
 p=np.asarray(p);q=np.asarray(q);c=q-p;t=np.clip((v-p)@c/(c@c),0,1);return np.linalg.norm(v-p-t[:,None]*c,axis=1)
di=dist(raw,[-62,-46,1321],[-134,-53,1345]);do=dist(raw,[-14,-30,1260],[-14,-30,1070])
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));a=next(x for x in atlas['verified']if x['id']=='FMA13395');f=Path('/tmp/atlas0530/FMA13395.stl');assert H(f.read_bytes())==a['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(f));reader.Update();o=reader.GetOutput();V=vtk_to_numpy(o.GetPoints().GetData()).astype(float);F=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(V,F)as M:d,f,b,fl,_=M.query(raw,threads=4)
X=np.c_[-(raw[:,0]+14),1.7/S+raw[:,2]-1341,raw[:,1]+72+.08/S];t=next(x for x in next(p for p in sr['rawReplay']['rows']if p['angle']==135.)['modes']if x['mode']=='smooth');rr=(R/t['positions']['name']).read_bytes();assert H(rr)==t['positions']['sha'];Yt=np.frombuffer(rr,'<f8').reshape(-1,3)/S
tags=['lower-smooth-ambient-a135-h16-rank00200','lower-scapula-gap-a0200','lower-smooth-ambient-a135-h12-rank00200'];out={}
ss=Path('research/20261231-1000/component-grid1000.py').read_text();exec(ss[ss.index('def weights('):ss.index('def locks(')])
masks={'all':np.ones(len(w),bool),'weight_ge90':w>=.9,'weight_ge95':w>=.95,'weight_ge99':w>=.99,'source_distance_le1':abs(d)<=1,'source_distance_le2':abs(d)<=2,'proxy_lt8':di<8,'proxy_lt12':di<12}
for tag in tags:
 z=np.load(D/(tag+'.npz'));j,ww=weights(X,z['lo'],z['n'],float(z['step']));Y=np.einsum('ij,ijk->ik',ww,z['field'][j]);error=np.linalg.norm(Yt-Y,axis=1);deform=np.linalg.norm(Y-X,axis=1);req=np.linalg.norm(Yt-X,axis=1);out[tag]={k:dict(points=int(m.sum()),errorRMSMm=float(np.sqrt(np.mean(error[m]**2)))if m.any()else None,maxErrorMm=float(error[m].max())if m.any()else None,meanDisplacement=[float(np.mean(v[m]))for v in [deform,req]]if m.any()else None)for k,m in masks.items()}
def vals(m):
 return dict(points=int(m.sum()),weightMin=float(w[m].min())if m.any()else None,weightMax=float(w[m].max())if m.any()else None,proxyMinMm=float(di[m].min())if m.any()else None,actualSurfaceMinAbsMm=float(abs(d[m]).min())if m.any()else None)
ii=np.argsort(abs(d))[:20];jj=np.argsort(di)[:20]
r=dict(scope=__doc__,proxyPathAtlas=[[-62,-46,1321],[-134,-53,1345]],proxyExactPinHeuristicCount=int(((di<8)&(di<do*.75)).sum()),inheritedScapulaExactPins=int((w==1).sum()),trueDistanceFlagged=int((fl!=0).sum()),sourceScapulaPenetratingPoints=int((d<0).sum()),stats={k:vals(m)for k,m in masks.items()},closestSource=[dict(atlas=raw[i].tolist(),distance=float(d[i]),proxyDist=float(di[i]),weight=float(w[i]),boneAtlas=np.einsum('i,ij->j',b[i],V[F[f[i]]]).tolist())for i in ii],closestProxy=[dict(atlas=raw[i].tolist(),proxyDist=float(di[i]),boneDistance=float(d[i]),weight=float(w[i]))for i in jj],candidateTargetErrors=out,releaseReady=False)
(G/'lower-insertion-witness0200.json').write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items()if k not in ['closestSource','closestProxy']})
