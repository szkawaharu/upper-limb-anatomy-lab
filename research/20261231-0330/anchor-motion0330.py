"""Explain short first-source ray middle-trap visibility via its original
trunk/scapula binding rather than falsely pinning it to the moving clavicle.
Rigid and bone-weighted comparisons are modeled diagnostic, not anatomy."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
D=Path('work0330');R=Path('/tmp/stock-trap0330');A=D/'payload';S=.00555;q=json.load(open(D/'results/other-source-targets0330.json'));r=json.load(open(A/'trap-compare-manifest.json'));K='v59TrapMiddle';V=np.fromfile(R/'reference'/f'{K}-rest.bin','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/'reference'/f'{K}-faces.bin','<u4').reshape(-1,3);W=np.fromfile(R/'reference'/f'{K}-weights.bin','<f4');res=[];out=[]
def T(X,b):return Rotation.from_quat(b['q']).apply(X-np.array(b['rest'])/S)+np.array(b['p'])/S
z=np.array([-np.sqrt(.5)*np.cos(.075),np.sin(.075),np.sqrt(.5)*np.cos(.075)]);z/=np.linalg.norm(z)
for a in (30,60):
 posed=np.fromfile(R/f'{K}-{a}.f32','<f4').reshape(-1,3).astype(float)/S;rig=r['rig'][str(a)];s=T(V,rig['scapula']);c=T(V,rig['clavicle']);base=V+(s-V)*W[:,None]
 ww=[x for x in q['witnesses']if x['angle']==a and x['firstMuscle']==K and x['bone']=='clavicle' and x['distanceMm']<=20]
 for x in ww:
  f=F[x['face']];b=np.array(x['bary']);actual=np.sum(posed[f]*b[:,None],0);sc=np.sum(s[f]*b[:,None],0);cl=np.sum(c[f]*b[:,None],0);ba=np.sum(base[f]*b[:,None],0);bonePt=np.asarray(x['pointMm'])
  transverse=lambda v:float(np.linalg.norm(v-bonePt-np.dot(v-bonePt,z)*z))
  row={'angle':a,'pixel':x['pixel'],'sourceDistanceMm':x['distanceMm'],'sourceWeights':W[f].astype(float).tolist(),'minWeight':float(W[f].min()),'baryWeight':float(W[f]@b),'actualToClavicleRigidMm':float(np.linalg.norm(actual-cl)),'actualToScapulaRigidMm':float(np.linalg.norm(actual-sc)),'actualToOriginalBoneWeightedBaseMm':float(np.linalg.norm(actual-ba)),'scapulaClavicleRigidDifferenceMm':float(np.linalg.norm(sc-cl)),'actualTransverseRayMm':transverse(actual),'scapulaRigidTransverseRayMm':transverse(sc),'boneWeightedTransverseRayMm':transverse(ba),'actualDepthAheadBoneMm':float((actual-bonePt)@z),'sourceTriangle':x['face'],'sourceBary':x['bary'],'containsExactScapulaWeight':bool(np.any(W[f]==1)),'actualNewBeige':x['actualNewBeige']}
  out.append(row)
 for radius in (2,5,10,20):
  w=[x for x in out if x['angle']==a and x['sourceDistanceMm']<=radius];quant=lambda k:np.quantile([x[k]for x in w],[0,.25,.5,.75,1]).tolist()
  res.append({'angle':a,'sourceFirstWithinMm':radius,'count':len(w),'allVerticesWeightAbove.95':sum(x['minWeight']>.95 for x in w),'anyExactScapulaVertex':sum(x['containsExactScapulaWeight']for x in w),'baryWeightRange':quant('baryWeight'),'actualToClavicleRigidMm':quant('actualToClavicleRigidMm'),'actualToScapulaRigidMm':quant('actualToScapulaRigidMm'),'actualToBoneWeightedBaseMm':quant('actualToOriginalBoneWeightedBaseMm'),'scapulaVsClavicleRigidMm':quant('scapulaClavicleRigidDifferenceMm'),'actualTransverseMm':quant('actualTransverseRayMm'),'rigidScapulaTransverseMm':quant('scapulaRigidTransverseRayMm'),'boneWeightedBaseTransverseMm':quant('boneWeightedTransverseRayMm')})
  print(res[-1],flush=True)
(D/'results/anchor-motion0330.json').write_text(json.dumps({'scope':__doc__,'rows':res,'witnesses':out,'releaseReady':False},indent=2))
