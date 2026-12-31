"""Close-camera visible source-relative seam gradient objective. Within
a planar original parent and across natural source edges are distinct.
Only deformation excess is targeted; source dihedral is not erased.
Directional soft points are not attachment or contact waivers."""
from pathlib import Path
import numpy as np,json,gzip,sys,os
D=Path('../grid1400');G=Path('../grid2330');S=.00555;tag=sys.argv[1];threshold=float(sys.argv[2]) if len(sys.argv)>2 else 25.;cap=int(sys.argv[3])if len(sys.argv)>3 else 240
wits=json.load(gzip.open(G/'close-seam/close-seam-witnesses2330.json.gz'));z=np.load(D/(tag+'.npz'));Y=z['field'];owners=np.union1d(z['pinScapula'],z['pinHumerus']);src=Path('research/20261231-1000/component-grid1000.py').read_text();exec(src[src.index('def weights('):src.index('def locks(')])
def normg(T):
 u=T[1]-T[0];v=T[2]-T[0];nn=np.cross(u,v);ln=np.linalg.norm(nn);assert ln>1e-12;return u,v,nn/ln,ln
def grad_cos(T,other):
 u,v,n,l=normg(T);g=(other-(n@other)*n)/l;gb=np.cross(v,g);gc=np.cross(g,u);return np.array([-gb-gc,gb,gc])
rows=[];summary=[];cluster=os.environ.get('QA_CLUSTER','all')
if cluster=='central':
 actual=json.load(open(G/'combined-actual/receipt.json'));cams={45:actual['frames'][11]['camera'],0:actual['frames'][13]['camera']}
 def project(v,c):
  z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['yaw'])*np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z[1]=np.sin(c['pitch']);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=v-np.asarray(c['target']);return np.array([c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom']])
 def inside(r):
  return any(v in r['views'] and np.all(np.abs(project(np.array(r['poseMidMm'])*S,cams[yaw])-[370,310])<[150,130])for yaw,v in [(45,'45close'),(0,'0close')])
else:
 def inside(r):return True

for k in ['v60DeltMid','v60DeltPost']:
 P=D/(tag+'-parts');X=np.fromfile(P/f'{k}-source-mm.bin','<f8').reshape(-1,3);V=np.fromfile(P/f'{k}-decoded.bin','<f8').reshape(-1,3)/S;F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3)
 eligible=[r for r in wits if r['tag']==tag and r['muscle']==k and r['excessDeg']>threshold and int(r['viewBits'])&48 and inside(r)]
 def score(r):
  return max(r['sourceLengthMm'],.03)*(1+(r['excessDeg']-threshold)/max(threshold,1))**1.7 * sum('close'in v for v in r['views'])
 selected=sorted(eligible,key=score,reverse=True)[:cap];Gv=np.zeros_like(X)
 for r in selected:
  f0,f1=r['adjacentFaces'];T0,T1=V[F[f0]],V[F[f1]];n0=normg(T0)[2];n1=normg(T1)[2];cos=n0@n1
  gd=np.vstack([grad_cos(T0,n1),grad_cos(T1,n0)]);ix=np.r_[F[f0],F[f1]];uni=np.unique(ix);a=np.zeros((len(uni),3));np.add.at(a,np.searchsorted(uni,ix),gd);ln=np.linalg.norm(a)
  if ln>1e-12:Gv[uni]+=a*score(r)/ln
 pts=np.flatnonzero(np.linalg.norm(Gv,axis=1)>1e-10);j,w=weights(X[pts],z['lo'],z['n'],float(z['step']));free=((~np.isin(j,owners))&(w>1e-12)).any(1);mag=np.linalg.norm(Gv[pts],axis=1)
 a=np.zeros_like(Y)
 for i in range(len(pts)):np.add.at(a,j[i],w[i,:,None]*Gv[pts[i]])
 summary.append(dict(muscle=k,eligible=len(eligible),selected=len(selected),withinParent=sum(r['sameParent']for r in selected),sourceEdges=sum(not r['sameParent']for r in selected),selectedMax=max([r['excessDeg']for r in selected],default=0),vertexCount=len(pts),freeVertices=int(free.sum()),freeNodeGradientNorm=float(np.linalg.norm(a[np.setdiff1d(np.arange(len(Y)),owners)]))))
 for i in np.flatnonzero(free):
  v=int(pts[i]);g=Gv[v];target=g/np.linalg.norm(g);rows.append(dict(muscle=k,source=X[v].tolist(),current=V[v].tolist(),safeDelta=target.tolist(),safeAlpha=1.,visibilityWeight=float(mag[i]),sourceVertex=v))
 print(summary[-1],flush=True)
Path(os.environ.get('QA_GUIDE_OUT',str(G/'close-crease-guide2330.json'))).write_text(json.dumps(dict(scope=__doc__,kind='crease',candidate=tag,thresholdDeg=threshold,cluster=cluster,rows=rows,summary=summary,releaseReady=False),indent=2))
