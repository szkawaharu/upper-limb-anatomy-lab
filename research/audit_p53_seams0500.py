"""Exact coincident original vertices and deformed seam displacement, topology inventory
for actual 17-muscle p53 data; welding is diagnostic only, never modifies input/model."""
import json,hashlib,numpy as np
from pathlib import Path as P
D=P('recovery1229-0430/p53');R=json.load(open(D/'receipt.json'));s=.00555
def read(r,k,t):
 h=r[k];b=(D/h['file']).read_bytes();assert hashlib.sha256(b).hexdigest()==h['sha'];return np.frombuffer(b,t)
def edges(F):
 E,C=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0,return_counts=True)
 return E,C
def q(v):return [float(x)for x in np.quantile(v,[0,.5,.95,.99,1])]if len(v)else []
out=[]
for base in R['source'][0]['rows']:
 X=read(base,'rest','<f4').reshape(-1,3);F=read(base,'faces','<u4').reshape(-1,3).astype(int);wt=read(base,'weights','<f4')
 # Numpy ensures signed zero is equal. No tolerance-based merge.
 U,inv,C=np.unique(X,axis=0,return_inverse=True,return_counts=True);multi=np.flatnonzero(C>1);groups=[np.flatnonzero(inv==i)for i in multi]
 E,Ec=edges(F);G=inv[F];deg=(G[:,0]==G[:,1])|(G[:,0]==G[:,2])|(G[:,1]==G[:,2]);UG,UC=edges(G[~deg]);dupFaces=np.unique(np.sort(G[~deg],axis=1),axis=0,return_counts=True)[1]
 row={'id':base['id'],'vertices':len(X),'faces':len(F),'exactUniqueCoordinates':len(U),'duplicateVertices':int(len(X)-len(U)),'duplicateGroups':len(groups),'maxGroupSize':int(C.max()),'groupWeightRange':q(np.array([wt[g].max()-wt[g].min()for g in groups])),'originalBoundaryEdges':int((Ec==1).sum()),'originalNonmanifoldEdges':int((Ec>2).sum()),'weldDegenerateFaces':int(deg.sum()),'weldDuplicateFaceExcess':int((dupFaces-1).sum()),'weldBoundaryEdges':int((UC==1).sum()),'weldNonmanifoldEdges':int((UC>2).sum()),'poses':[]}
 for pose in R['source']:
  r=next(x for x in pose['rows']if x['id']==base['id']);assert r['rest']['sha']==base['rest']['sha'] and r['faces']['sha']==base['faces']['sha'];Y=read(r,'positions','<f4').reshape(-1,3).astype(float)/s
  maxD=[];bad=[]
  for g in groups:
   z=Y[g];m=float(np.linalg.norm(z[:,None]-z[None,:],axis=2).max());maxD.append(m)
   if m>.1:bad.append({'indices':g.tolist(),'mm':m,'weights':wt[g].tolist()})
  row['poses'].append({'elev':pose['elev'],'coincidentSourceGroupsMaxSeparationMm':q(np.array(maxD)),'groupsOver.1mm':len(bad),'examples':sorted(bad,key=lambda x:-x['mm'])[:12]})
 out.append(row);print(row['id'],'dup',row['duplicateVertices'],'boundary old/welded',row['originalBoundaryEdges'],row['weldBoundaryEdges'],'nonmanifold',row['originalNonmanifoldEdges'],row['weldNonmanifoldEdges'],'diverged',[(p['elev'],p['groupsOver.1mm'],p['coincidentSourceGroupsMaxSeparationMm'][-1] if p['coincidentSourceGroupsMaxSeparationMm']else 0)for p in row['poses']],flush=True)
P('recovery1229-0500/p53-seam-audit.json').write_text(json.dumps({'scope':__doc__,'rows':out,'complete':len(out)==17,'releaseReady':False},indent=2))
