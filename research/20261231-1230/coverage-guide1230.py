"""Actual visible bone-opening coverage guide using nearby FREE native
LAT source surface points rather than forcing stock's same-point placement.
Select existing split source vertices from the same source component, using
actual posed proximity and projected owner-nullspace freedom. A screen-space
research objective for a measured pose, not a guaranteed cover, clinical
shape or released attachment change."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util
from scipy.spatial import cKDTree
P=Path('../grid1200');O=Path('../grid1230');S=.00555
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def generate():
 mat=load('mat','research/20261231-1000/component-material1000.py');p=mat.p;g=p.g;orig=g.grp.copy();g.grp=np.zeros_like(g.grp)
 r=json.load(open(O/'common-visible-correspondence1230.json'));cams={x['view']:x['r']['camera']for x in json.load(open('../cull1030/receipt.json'))['boneReferences']};rows=[];out=[]
 for mode in ['fixed','slide']:
  label=f'commonrefine-{mode}-h12-p000-w2.5';D=P/(label+'-part');q=json.load(open(D/'receipt.json'));X=np.fromfile(D/f'{mode}-source-mm.bin','<f8').reshape(-1,3);Y=np.fromfile(D/f'{mode}-decoded.bin','<f8').reshape(-1,3)/S;F=np.fromfile(D/f'{mode}-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(D/f'{mode}-parents.bin','<u4');assert g.H(X.tobytes())==q['sourceMmSHA'] and g.H((D/f'{mode}-decoded.bin').read_bytes())==q['decodedSHA'] and g.H(F.tobytes())==q['facesSHA'] and g.H(pa.tobytes())==q['parentSHA']
  lo,n,node,ix,pin,po,support,V,d,info=p.constraint(0,mode,12,(0,0,0),90);j,w=g.weights(X,lo,n,12);ind=np.full(len(node),-1,int);ind[support]=np.arange(len(support));loc=ind[j];mask=loc>=0;G=V.T@V;kl=np.maximum(loc,0);v=np.einsum('ni,nij,nj->n',w*mask,G[kl[:,:,None],kl[:,None,:]],w*mask);free=np.maximum(np.sum(w*w,axis=1)-v,0)
  group=orig[g.F[pa,0]]
  for view,cam in cams.items():
   v=np.array([np.sin(cam['yaw'])*np.cos(cam['pitch']),np.sin(cam['pitch']),np.cos(cam['yaw'])*np.cos(cam['pitch'])]);vx=np.cross([0.,1.,0.],v);vx/=np.linalg.norm(vx);vy=np.cross(v,vx);T=np.stack([vx,vy,.35*v]);known=[x for x in r['samples']if x['mode']==mode and x['view']==view and x['sourceDistanceMm']<=.5];choices=[]
   for c in sorted({x['group']for x in known}):
    ids=np.unique(F[group==c]);ids=ids[free[ids]>.08];assert len(ids);tree=cKDTree(Y[ids]@T.T)
    props=[x for x in known if x['group']==c];used=set()
    for a in props:
     target=np.array(a['stockPosePoint'])/S
     ds,ii=tree.query(target@T.T,k=min(48,len(ids)));cand=ids[ii];score=ds**2/(.15+free[cand]);# collision with repeated guide samples is a soft penalty only
     score+=np.array([1.5 if int(i) in used else 0. for i in cand]);k=int(cand[np.argmin(score)]);used.add(k);diff=Y[k]-target;screen=float(np.linalg.norm(diff@T[:2].T));dep=float(diff@v)
     choices.append({'mode':mode,'view':view,'xy':a['xy'],'group':c,'oldNativeTriangle':a['nativeTriangle'],'oldScreenMismatchPx':a['screenDistancePx'],'sourceVertex':k,'sourcePointMm':X[k].tolist(),'stockPointMm':target.tolist(),'freeSensitivitySquared':float(free[k]),'projectedDistanceMm':screen,'depthDifferenceMm':dep,'currentPointMm':Y[k].tolist()})
   rows.append({'mode':mode,'view':view,'samples':len(choices),'distinctSourceVertices':len(set(a['sourceVertex']for a in choices)),'medianProjectedDistanceMm':float(np.median([a['projectedDistanceMm']for a in choices])),'maxProjectedDistanceMm':max(a['projectedDistanceMm']for a in choices),'medianDepthDifferenceMm':float(np.median([a['depthDifferenceMm']for a in choices])),'minFreedomSquared':min(a['freeSensitivitySquared']for a in choices)})
   out.extend(choices);print(rows[-1],flush=True)
 (O/'coverage-guide1230.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'samples':out,'releaseReady':False},indent=2))
class Coverage:
 def __init__(self,g,ch,mode):
  self.ch=ch;self.rows=json.load(open(O/'coverage-guide1230.json'));a=[x for x in self.rows['samples']if x['mode']==mode];cams={x['view']:x['r']['camera']for x in json.load(open('../cull1030/receipt.json'))['boneReferences']}
  x=np.array([b['sourcePointMm']for b in a]);self.dest=np.array([b['stockPointMm']for b in a]);self.j,self.w=g.weights(x,ch.lo,ch.n,ch.h)
  self.Z=np.array([[np.sin(cams[b['view']]['yaw'])*np.cos(cams[b['view']]['pitch']),np.sin(cams[b['view']]['pitch']),np.cos(cams[b['view']]['yaw'])*np.cos(cams[b['view']]['pitch'])]for b in a]);self.P=np.eye(3)-self.Z[:,:,None]*self.Z[:,None,:]
 def metric(self,Y,gradient=False):
  pos=np.einsum('ij,ijk->ik',self.w,Y[self.j]);D=pos-self.dest;v=np.einsum('ijk,ik->ij',self.P,D);dep=np.minimum(np.einsum('ij,ij->i',D,self.Z),0);loss=float(np.sum(v*v)+.25*np.dot(dep,dep));q={'coverageSamples':len(D),'coverageProjectionRMSmm':float(np.sqrt(np.sum(v*v)/len(D))),'coverageBehindStockRMSmm':float(np.sqrt(np.dot(dep,dep)/len(D))),'coverageLoss':loss}
  if not gradient:return q
  return q,self.ch.scatter(self.j,self.w,2*v+.5*dep[:,None]*self.Z)
if __name__=='__main__':generate()
