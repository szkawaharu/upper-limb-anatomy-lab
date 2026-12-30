"""Discrete scan of scalar screw orbit for the 291 bad R7 original vertices.
Uses actual 135 degree rig and immutable atlas R6/R7/scapula. Source-depth
allowance 0.1 mm. This is pointwise feasibility only, not joint feasibility,
triangle contact, a continuous weight certificate, or a correction."""
from pathlib import Path
import json,gzip,hashlib,numpy as np,vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
from scipy.spatial.transform import Rotation
D=Path('work0330');R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0500/results');S=.00555;k='v58RhomboidMajor'
rig0=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));rig=next(x['bones']for x in rig0['stockFrames']if x['angle']==135 and x['yaw']==315)
r=json.load(open(O/f'{k}-chartbest-bone0430.json'));ids=np.array(next(row['newBadVertexIDs']for row in r['rows']if row['bone']=='R7'),int)
X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;Y=np.fromfile(O/f'{k}-chartbest-135.f32','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/f'{k}-weights.bin','<f4');q=json.load(open(O/'chartbest0500.json'));terms=np.array(q['selected']['terms']);coef=np.array(q['selected']['params']);z=(X[ids]-q['sourceCenterMm'])/q['sourceScaleMm'];A=np.prod(z[:,None,:]**terms[None,:,:],2);t=np.clip(A@coef,0,1)
for upper in (False,True):
 a=1-A@coef if upper else A@coef;m=(a>0)&(a<.015);u=a[m]/.015;val=.015*(6*u**3-8*u**4+3*u**5);t[m]=1-val if upper else val
b=rig['scapula'];rot=Rotation.from_quat(b['q']);r0=np.array(b['rest'])/S;off=np.array(b['p'])/S;om=rot.as_rotvec();d=off-r0;th=np.linalg.norm(om);K=np.array([[0,-om[2],om[1]],[om[2],0,-om[0]],[-om[1],om[0],0.]]);K2=K@K;V=np.eye(3)+(1-np.cos(th))/th**2*K+(th-np.sin(th))/th**3*K2;vel=np.linalg.solve(V,d)
grid=np.linspace(0,1,201);ta=grid[:,None,None];tv=((ta*np.eye(3)+(1-np.cos(th*ta))/th**2*K+(th*ta-np.sin(th*ta))/th**3*K2)@vel)
W=Rotation.from_rotvec(grid[:,None]*om).as_matrix();P=np.einsum('mij,nj->nmi',W,X[ids]-r0)+r0+tv[None,:,:]
import re
html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));boneIds={'scapula':'FMA13395.stl'};boneIds.update({x['id']:x['file']for x in man});atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);verified={x['id']:x for x in atlas['verified']}
ok={};cur={};source={};identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
for k0 in ('R7','R6','scapula'):
 fn=boneIds[k0];p=Path('/tmp/atlas0530')/fn;assert hashlib.sha256(p.read_bytes()).hexdigest()==verified[fn[:-4]]['sha256'];sr=vtk.vtkSTLReader();sr.SetFileName(str(p));sr.Update();b=sr.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];b.GetPoints().SetData(numpy_to_vtk(v,deep=True));b.Modified()
 ed=vtk.vtkFeatureEdges();ed.SetInputData(b);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();assert ed.GetOutput().GetNumberOfCells()==0
 di=vtk.vtkImplicitPolyDataDistance();di.SetInput(b);s=np.array([di.EvaluateFunction(v)for v in X[ids]]);a=rig.get(k0,identity);rot=Rotation.from_quat(a['q']);off=np.array(a['p'])/S;rest=np.array(a['rest'])/S;points=rot.inv().apply(P.reshape(-1,3)-off)+rest;dep=np.array([di.EvaluateFunction(v)for v in points]).reshape(len(ids),len(grid));allow=np.maximum(-s,0)+.1;ok[k0]=dep+allow[:,None]>=0;cur[k0]=np.array([di.EvaluateFunction(v)for v in rot.inv().apply(Y[ids]-off)+rest])+allow;source[k0]=s
 print(k0,'pointwise orbit clear',int(ok[k0].any(1).sum()),'current adverse',int((cur[k0]<0).sum()),flush=True)
nearids=np.array(json.load(open(O/'high-motion-audit0500.json'))['softSourceScapulaTargetIDs'][k],int);near=np.isin(ids,nearids)
hard=w[ids];own=(hard==0)|(hard==1);admissible=np.ones_like(ok['R7']);admissible[own]=np.abs(grid[None,:]-hard[own,None])<1e-10;admissible[near]&=grid[None,:]>=.5*hard[near,None]
allok=ok['R7']&ok['R6']&ok['scapula']&admissible;delta=np.where(allok,np.abs(grid[None,:]-t[:,None]),np.inf);di=np.min(delta,axis=1)
best=grid[np.argmin(delta,axis=1)]
segments=[]
for row in allok:
 x=np.r_[False,row,False].astype(int);start=np.flatnonzero(np.diff(x)==1);end=np.flatnonzero(np.diff(x)==-1)-1;segments.append([[float(grid[i]),float(grid[j])]for i,j in zip(start,end)])
out={'nearestSampledClearWeightDirectionCounts':{'increasing':int(((best>t)&np.isfinite(di)).sum()),'decreasing':int(((best<t)&np.isfinite(di)).sum())},'scope':__doc__,'vertices':len(ids),'gridSteps':len(grid),'softNearCount':int(near.sum()),'exactOwnerCount':int(own.sum()),'r7ClearPointwise':int(ok['R7'].any(1).sum()),'all3ClearPointwise':int(allok.any(1).sum()),'noSampledClearanceIDs':ids[~allok.any(1)].tolist(),'minWeightChangeQuantiles':np.quantile(di[np.isfinite(di)],[0,.25,.5,.75,1]).tolist() if np.isfinite(di).any() else None,'rows':[{'id':int(i),'currentWeight':float(tt),'originalWeight':float(ww),'near':bool(nn),'minimumWeightChange':float(dd) if np.isfinite(dd)else None,'nearestSampledClearWeight':float(bb)if np.isfinite(dd)else None,'sampledClearWeightSegments':ss}for i,tt,ww,nn,dd,bb,ss in zip(ids,t,hard,near,di,best,segments)],'releaseReady':False}
(O/'chart-orbit-feasibility0500.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k not in ('rows','noSampledClearanceIDs')})
