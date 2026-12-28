"""Exact pinned source vs ordinary displayed procedural cuff geometry, in native common coordinates.
Not attachment histology, clinical validation or release proof."""
from pathlib import Path as P
import numpy as np, json, hashlib, vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk,numpy_to_vtkIdTypeArray
from scipy.spatial.transform import Rotation
D=P('recovery1229-0730'); AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas'); A=P('recovery1229-0700/procedural')
s=.00555; H=lambda b:hashlib.sha256(b).hexdigest()
R=json.load(open(A/'receipt.json')); assert R['complete']
pose=next(x for x in R['frames']if x['elev']==0); meta=pose['meta']
assert meta['scale']==s
helper=P('recovery1229-0530/fixed_contact0530.py').read_text();exec(compile(helper[helper.index('class Bone:'):helper.index('rows=[]')],'bone helper','exec'))
bones={k:Bone(fn,meta['bones'][k]) for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
sources={
 'supraspinatus':('FMA32544','435e107f780c542fe3e8160af4e91cc606b76db9',[-71,-53,1357],[-113,-52,1364],[-181,-65,1335],[-184,-63,1329]),
 'infraspinatus':('FMA32547','02dc631cc6312511db9824eee7f7667ec23f1f8c',[-61,-47,1318],[-81,-50,1202],[-182,-62,1321],[-183,-59,1311]),
 'teresMinor':('FMA32553','fb70bdfcf2355081b7e6d017a55da61acc1f629f',[-135,-49,1283],[-119,-50,1226],[-179,-58,1305],[-181,-56,1297]),
 'teresMajor':('FMA32551','6797c175d09a1f5b994887ba2e6b680e4c477b4b',[-96,-50,1199],[-118,-53,1168],[-173,-94,1310],[-177,-93,1301])}
def world(v):
 v=np.asarray(v,float);return np.c_[-(v[:,0]+14),1.70/s+v[:,2]-1341,v[:,1]+72+.08/s]
def transform(B,V):return B.rot.apply(V-B.rest)+B.p
def poly(V,F):
 p=vtk.vtkPolyData();q=vtk.vtkPoints();q.SetData(numpy_to_vtk(V,deep=True));p.SetPoints(q)
 c=vtk.vtkCellArray();ct=np.c_[np.full(len(F),3,dtype=np.int64),F].astype(np.int64).ravel();c.SetCells(len(F),numpy_to_vtkIdTypeArray(ct,deep=True));p.SetPolys(c);return p
def implicit(V,F):
 d=vtk.vtkImplicitPolyDataDistance();d.SetInput(poly(V,F));return d
def signed(d,V):return np.array([d.EvaluateFunction(x)for x in V])
def closest(d,V):
 Q=np.empty_like(V);z=np.empty(len(V))
 for i,x in enumerate(V):
  p=[0.,0.,0.];z[i]=d.EvaluateFunctionAndGetClosestPoint(x,p);Q[i]=p
 assert np.max(abs(np.linalg.norm(Q-V,axis=1)-abs(z)))<1e-4
 return z,Q
def stats(z):
 return {'n':int(len(z)),'min':float(z.min()),'p05':float(np.quantile(z,.05)),'p50':float(np.median(z)),'p95':float(np.quantile(z,.95)),'max':float(z.max()),'absLe2':int((abs(z)<=2).sum()),'absLe5':int((abs(z)<=5).sum()),'insideOver1':int((z<-1).sum())}
def qweighted(z,w):
 ix=z.argsort();z=z[ix];w=w[ix].cumsum()/w.sum();return np.interp([.05,.25,.5,.75,.95],w,z).tolist()
def surface(V,F):Y=V[F];return Y.mean(1),np.linalg.norm(np.cross(Y[:,1]-Y[:,0],Y[:,2]-Y[:,0]),axis=1)/2
def meshstat(V,F):
 edges=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,ec=np.unique(edges,axis=0,return_counts=True);Y=V[F]
 return {'V':len(V),'F':len(F),'boundaryEdges':int((ec==1).sum()),'nonmanifoldEdges':int((ec>2).sum()),'areaMm2':float(surface(V,F)[1].sum()),'signedVolumeMm3':float(np.einsum('ij,ij->i',Y[:,0],np.cross(Y[:,1],Y[:,2])).sum()/6),'boundsMm':[V.min(0).tolist(),V.max(0).tolist()]}
def readsource(id,oid):
 b=(D/'source'/f'{id}.stl').read_bytes();assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()==oid
 a=vtk.vtkSTLReader();a.SetFileName(str(D/'source'/f'{id}.stl'));a.Update();v=world(vtk_to_numpy(a.GetOutput().GetPoints().GetData()));f=vtk_to_numpy(a.GetOutput().GetPolys().GetData()).reshape(-1,4)[:,1:].astype(int);return v,f,H(b)
def actual(e,name):
 r=next(x for x in next(y for y in R['frames']if y['elev']==e)['rows']if x['name']==name)
 a=(A/f'{e}-{name}-positions.f32').read_bytes();b=(A/f'{e}-{name}-faces.u32').read_bytes()
 assert r['uploadExact'] and not r['skin'] and H(a)==r['positionsSHA'] and H(b)==r['facesSHA'];return np.frombuffer(a,'<f4').reshape(-1,3).astype(float)/s,np.frombuffer(b,'<u4').reshape(-1,3).astype(int)
def distline(V,A,B):
 d=B-A;w=np.clip((V-A)@d/(d@d),0,1);return np.linalg.norm(V-(A+w[:,None]*d),axis=1)
def plot_outline(ax,V,F,a,b,color):
 # plot triangular boundary projection using point silhouette surface fill
 import matplotlib.tri as tri
 tr=tri.Triangulation(V[:,a],V[:,b],F)
 ax.tripcolor(tr,np.ones(len(F)),facecolors=np.ones(len(F)),cmap='Greys',alpha=.055,edgecolors=color,linewidth=.08) if False else ax.scatter(V[:,a],V[:,b],s=.4,c=color,alpha=.30)
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
fig,axes=plt.subplots(4,3,figsize=(14,15),layout='constrained')
BSc=vtk_to_numpy(bones['scapula'].poly.GetPoints().GetData());BHu=transform(bones['humerus'],vtk_to_numpy(bones['humerus'].poly.GetPoints().GetData()))
rows=[]
for j,(name,(id,oid,oA,oB,iA,iB)) in enumerate(sources.items()):
 V,F,sha=readsource(id,oid);X,G=actual(0,name);T,J=actual(0,'tendon'+name[0].upper()+name[1:])
 W=transform(bones['scapula'],V);Y=np.concatenate([X,T]);K=np.concatenate([G,J+len(X)])
 dSc,Qsc=closest(bones['scapula'].d,V);dHu,Qhu=closest(bones['humerus'].d,V)
 # strictly source-only near-scapula / near-humerus groups (unambiguous separation).
 coreO=(abs(dSc)<=2)&(abs(dHu)>10);coreI=(abs(dHu)<=2)&(abs(dSc)>10)
 srcD=implicit(W,F);actualD=implicit(Y,K);cV,aV=surface(W,F);cY,aY=surface(Y,K)
 # compare origin / insertion to corresponding bone frames; no pose-derived mask or adaptation.
 Ys=transform(bones['scapula'],V[coreO]);Yi=transform(bones['humerus'],V[coreI])
 orLine=world([oA,oB]);insLine=world([iA,iB])
 origPlate=np.r_[np.arange(11),121+np.arange(11)]
 insTendon=np.r_[np.arange(66,77),77+np.arange(66,77)]
 assert len(T)==154 and len(X)==242
 origPlate=X[origPlate];insTendon=T[insTendon]
 row={'name':name,'atlas':id,'gitBlob':oid,'sha256':sha,'source':meshstat(V,F),'proceduralMuscle':meshstat(X,G),'proceduralTendon':meshstat(T,J),
 'sourceScapulaDistance':stats(dSc),'sourceHumerusDistance':stats(dHu),
 'sourceScapulaCoreN':int(coreO.sum()),'sourceHumerusCoreN':int(coreI.sum()),
 'legacyOriginLineToReference':stats(abs(signed(implicit(V,F),np.linspace(orLine[0],orLine[1],101)))),'legacyInsertionLineToReference':stats(abs(signed(implicit(V,F),np.linspace(insLine[0],insLine[1],101)))),
 'sourceToProceduralAreaWeightedAbsMm':qweighted(abs(signed(actualD,cV)),aV),'proceduralToSourceScapulaRigidAreaWeightedAbsMm':qweighted(abs(signed(srcD,cY)),aY),
 'actualOriginStripToSource':stats(abs(signed(srcD,origPlate))), 'actualOriginStripToScapula':stats(bones['scapula'].signed(origPlate)),
 'actualInsertionStripToHumerus':stats(bones['humerus'].signed(insTendon)),
 'actualInsertionStripToSourceHumerusRigid':stats(abs(signed(implicit(transform(bones['humerus'],V),F),insTendon))),
 'sourceScapulaCoreToActual':stats(abs(signed(actualD,Ys))) if len(Ys) else None,'sourceHumerusCoreToActual':stats(abs(signed(actualD,Yi))) if len(Yi) else None,
 'actualPlateScapulaSigned':stats(bones['scapula'].signed(X)),'actualTendonHumerusSigned':stats(bones['humerus'].signed(T))}
 rows.append(row);print(json.dumps(row),flush=True)
 np.savez_compressed(D/f'{name}-source.npz',source=V,faces=F,scapulaDistance=dSc,humerusDistance=dHu,sourceScapulaCore=coreO,sourceHumerusCore=coreI,actualMuscle=X,actualMuscleFaces=G,actualTendon=T,actualTendonFaces=J)
 for k,(a,b) in enumerate([(0,1),(0,2),(2,1)]):
  ax=axes[j,k];ax.scatter(BSc[:,a],BSc[:,b],s=.25,c='#888888',alpha=.16);ax.scatter(BHu[:,a],BHu[:,b],s=.25,c='#999999',alpha=.11)
  ax.scatter(W[:,a],W[:,b],s=.45,c='#215a95',alpha=.24,label='Pinned source (scapula frame)')
  ax.scatter(X[:,a],X[:,b],s=8,c='#db582b',alpha=.54,label='Actual procedural muscle')
  ax.scatter(T[:,a],T[:,b],s=6,c='#bf861b',alpha=.53,label='Actual tendon')
  ax.scatter(origPlate[:,a],origPlate[:,b],s=14,c='#f52e09',label='Actual origin strip')
  ax.scatter(Yi[:,a],Yi[:,b],s=2,c='#258a56',alpha=.4,label='Source humerus-near group (posed)')
  vv=np.r_[W,Y];lo=vv.min(0)-15;hi=vv.max(0)+15;ax.set_xlim(lo[a],hi[a]);ax.set_ylim(lo[b],hi[b]);ax.set_title(name+' '+['posterior','superior','lateral'][k]);ax.set_aspect('equal');ax.grid(alpha=.14)
  if j==0 and k==0:ax.legend(loc='best',fontsize=7)
fig.savefig(D/'source-vs-procedural.png',dpi=150)
(D/'source-audit.json').write_text(json.dumps({'scope':__doc__,'sourceCommit':'2c83c698788cff57f6317bddcf712e7acfbea7d8','meta':meta,'rows':rows,'releaseReady':False},indent=2))
