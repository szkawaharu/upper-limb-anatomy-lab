"""Compare original source middle/lower trapezius insertion proximity to independently extracted scapular spine ridge; no weight edits."""
from pathlib import Path as P
import json,numpy as np,hashlib,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
D=P('recovery1229-0530');A=P('recovery1229-0430/p53');O=P('recovery1229-0700');s=.00555
R=json.load(open(A/'receipt.json'));pose=next(x for x in R['source']if x['elev']==101)
AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas')
src=(D/'fixed_contact0530.py').read_text();exec(compile(src[src.index('class Bone:'):src.index('rows=[]')],'Bone helper','exec'))
bone=Bone('FMA13395.stl',pose['meta']['bones']['scapula']);clav=Bone('FMA13322.stl',pose['meta']['bones']['clavicle'])
S=np.load(O/'section/origin-section.npz');sec=json.load(open(O/'section/receipt.json'));basis=S['basis'];TS=S['TS'];ridge=S['stableRidge'];runs=sec['stableRuns']
defloc=lambda X:(X-TS)@basis
def pathdist(P,Q):
 vals=[]
 for a,b in zip(Q[:-1],Q[1:]):
  d=b-a;t=np.clip((P-a)@d/(d@d),0,1);vals.append(np.linalg.norm(P-a-t[:,None]*d,axis=1))
 return np.min(vals,axis=0)
def stableDist(P):return np.min([pathdist(P,ridge[i:j])for i,j in runs],axis=0)
def closest(B,V):
 Q=np.empty_like(V);d=np.empty(len(V))
 for i,x in enumerate(V):
  out=[0.,0.,0.];d[i]=B.d.EvaluateFunctionAndGetClosestPoint(x,out);Q[i]=out
 assert np.max(abs(np.linalg.norm(Q-V,axis=1)-abs(d)))<1e-4
 return d,Q
def data(row,key,dt,n):
 r=row[key];b=(A/r['file']).read_bytes();assert hashlib.sha256(b).hexdigest()==r['sha'];return np.frombuffer(b,dt).reshape(-1,n)
rows=[]
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,ax=plt.subplots(2,2,figsize=(12,9),layout='constrained');B=defloc(vtk_to_numpy(bone.poly.GetPoints().GetData()).astype(float));RI=defloc(ridge)
for j,id in enumerate(['v59TrapMiddle','v59TrapLower']):
 p=next(x for x in pose['rows']if x['id']==id);V=data(p,'rest','<f4',3).astype(float)/s;w=data(p,'weights','<f4',1).ravel();d,Q=closest(bone,V);q=defloc(Q);dist=stableDist(Q);rv=np.interp(q[:,0],RI[:,0],RI[:,1]);vOff=q[:,1]-rv
 r={'id':id,'vertices':len(V),'oldInsertionPinned':int((w==1).sum()),'oldWeightMax':float(w.max()),'groups':[]}
 for name,sel in [('oldFixed',w==1),('top1pct',w>=np.quantile(w,.99)),('bone2_stable5',(abs(d)<=2)&(dist<=5)),('bone2_stable2',(abs(d)<=2)&(dist<=2))]:
  if not sel.any():r['groups'].append({'id':name,'count':0});continue
  r['groups'].append({'id':name,'count':int(sel.sum()),'boneAbsPercentiles':np.quantile(abs(d[sel]),[0,.5,.95,1]).tolist(),'stablePathPercentiles':np.quantile(dist[sel],[0,.5,.95,1]).tolist(),'vOffsetPercentiles':np.quantile(vOff[sel],[0,.5,.95,1]).tolist(),'uExtent':[float(q[sel,0].min()),float(q[sel,0].max())]})
 rows.append(r);print(json.dumps(r),flush=True)
 for k,(a,b)in enumerate([(0,1),(0,2)]):
  X=ax[j,k];X.scatter(B[:,a],B[:,b],s=.4,c='#999999',alpha=.4);X.plot(RI[:,a],RI[:,b],color='#10753c',linewidth=1.5)
  v=defloc(V);X.scatter(v[:,a],v[:,b],s=.3,c='#9065bd',alpha=.3)
  sel=(abs(d)<=2)&(dist<=5);X.scatter(q[sel,a],q[sel,b],s=6,c='#007bb7',label='source <=2mm and crest <=5mm')
  pin=w==1;X.scatter(q[pin,a],q[pin,b],s=6,c='#fc851e',label='old fixed projection')
  X.set_aspect('equal');X.legend(fontsize=7);X.set_title(id+(' plane'if k==0 else ' posterior depth'));X.grid(alpha=.15)
fig.savefig(O/'trapezius-source-ridge.png',dpi=130);plt.close(fig)
(O/'trapezius-source-ridge.json').write_text(json.dumps({'scope':__doc__,'anatomicalReference':'https://pubmed.ncbi.nlm.nih.gov/25704210/','rows':rows,'releaseReady':False},indent=2))
