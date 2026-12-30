"""Conservative source-space rollback of isotropic candidate where new relative
shape or exact contact violations appear. It can reject all repair if needed;
not a guarantee of absolute shape, self contact, bones or continuum."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
D=Path('work0230trap');R=Path('/tmp/stock-trap0230');Q=Path('/tmp/trap-field-diagnostic0230');S=.00555
exec(Path(D/'flap-provenance0230.py').read_text().split('roi=(335')[0])
E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);w=np.linalg.norm(X[E[:,0]]-X[E[:,1]],axis=1)/S
G=csr_matrix((np.r_[w,w],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(X),len(X)))
def read(p):return np.fromfile(p,'<f4').reshape(-1,3)
def stats(A):
 T=A[F];T0=X[F];area=lambda z:np.linalg.norm(np.cross(z[:,1]-z[:,0],z[:,2]-z[:,0]),axis=1)/2
 return np.linalg.norm(A[E[:,0]]-A[E[:,1]],axis=1)/np.maximum(w*S,1e-30),area(T)/np.maximum(area(T0),1e-30)
def issues(V,P):
 ev,av=stats(V.astype(float));ec,ac=stats(P.astype(float));eb=((ev<=2)&(ec>2))|((ev>=.5)&(ec<.5));ab=((av<=2)&(ac>2))|((av>=.5)&(ac<.5));return eb,ab,ec,ac
def smooth(x):x=np.clip(x,0,1);return x*x*(3-2*x)
angles=[0,1.25,30,60,90];stock={a:read(Q/f'v59TrapUpper-{a:g}.f32')for a in angles};cand={a:read(D/f'regularize-2-{a:g}.f32')for a in angles};bad=set()
for a in (30,60):
 sr=json.load(open(D/f'contacts-stock-{a}/receipt.json'));cr=json.load(open(D/f'contacts-regularize-2-{a}/receipt.json'))
 for u,v in zip(sr['rows'],cr['rows']):
  A0={tuple(z[:2])for z in u['newWitnesses']};B0={tuple(z[:2])for z in v['newWitnesses']}
  for i,j in B0-A0:bad.update(map(int,F[i]))
originalAdded=len(bad)
import sys
if len(sys.argv)>1 and sys.argv[1]=='continue':
 old=json.load(open(D/'regularize-guard0230.json'));bad.update(old['blocked'])
 for a in (30,60):
  sr=json.load(open(D/f'contacts-stock-{a}/receipt.json'));cr=json.load(open(D/f'contacts-regularize-guard-{a}/receipt.json'))
  for u,v in zip(sr['rows'],cr['rows']):
   A0={tuple(z[:2])for z in u['newWitnesses']};B0={tuple(z[:2])for z in v['newWitnesses']}
   for i,j in B0-A0:bad.update(map(int,F[i]))

history=[]
for it in range(20):
 pDist=dijkstra(G,indices=np.array(sorted(bad),int),min_only=True);mask=smooth(pDist/2);mask[list(bad)]=0
 cur={a:(stock[a].astype(float)+(cand[a].astype(float)-stock[a])*mask[:,None]).astype('<f4')for a in angles}
 new=set();rows=[]
 for a in angles:
  eb,ab,ec,ac=issues(stock[a],cur[a]);new.update(map(int,E[eb].ravel()));new.update(map(int,F[ab].ravel()));rows.append({'angle':a,'edgeMax':float(ec.max()),'newEdges':int(eb.sum()),'newAreas':int(ab.sum())})
 history.append({'iteration':it,'blocked':len(bad),'newVertices':len(new-bad),'rows':rows})
 if not new:break
 bad.update(new)
else:raise RuntimeError('relative shape rollback did not converge')
for a in angles:cur[a].tofile(D/f'regularize-guard-{a:g}.f32')
mask.astype('<f4').tofile(D/'regularize-guard-mask.f32')
out={'scope':__doc__,'originalContactBlockedVertices':originalAdded,'blocked':sorted(bad),'history':history,'rows':[],'releaseReady':False}
for a in angles:
 P=cur[a];V=stock[a];eb,ab,ec,ac=issues(V,P);row={'angle':a,'sha':H(P.tobytes()),'changedVertices':int(np.any(P!=V,axis=1).sum()),'edgeMax':float(ec.max()),'newEdges':int(eb.sum()),'newAreas':int(ab.sum())}
 if a in [30,60]:
  j,k=(0,1)if a==30 else(8,9);c=r['frames'][j]['camera'];box=(335,157,403,203);x0,y0,x1,y1=box
  img=np.asarray(Image.open(A/f'ablation-{j}.png').convert('RGBA'));hid=np.asarray(Image.open(A/f'ablation-{k}.png').convert('RGBA'));bg=img[30,700,:3].astype(int);fg=lambda z:np.any(np.abs(z.astype(int)-bg)>4,axis=2)
  flap=fg(img[y0:y1,x0:x1,:3])&~fg(hid[y0:y1,x0:x1,:3]);I,_=raster(project(P,c),F,box);row['removedCpuOriginalAblationPixels']=int((flap&(I<0)).sum())
 out['rows'].append(row)
(D/'regularize-guard0230.json').write_text(json.dumps(out,indent=2));print('guard',originalAdded,len(bad),len(history),out['rows'])
