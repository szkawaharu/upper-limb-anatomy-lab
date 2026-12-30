"""Source topology research diagnostic: fixed geodesic attenuation of unstable
fan displacement toward unchanged bone-weighted base. No pin relocation.
Not a contact-constrained solution or pass."""
import numpy as np, json, hashlib
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
from pathlib import Path
from PIL import Image
D=Path('work0230trap');R=Path('/tmp/stock-trap0230');Q=Path('/tmp/trap-field-diagnostic0230');S=.00555
exec(Path(D/'flap-provenance0230.py').read_text().split('roi=(335')[0])
W=np.fromfile(R/'reference/v59TrapUpper-weights.bin','<f4')
C=np.fromfile(D/'payload/trap-owner.u8','u1');Y=np.fromfile(D/'payload/trap-rest-mm.f64','<f8').reshape(-1,3)
# historical chart rest is WORLD axes in mm (exact scale mapping verified by previous recovery)
dist,near=cKDTree(Y*S).query(X);distpin,_=cKDTree(Y[C!=0]*S).query(X)
protected=(W==0)|(W==1)|((C[near]!=0)&(dist<=.7*S))|(distpin<=.7*S)
E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0)
w=np.linalg.norm(X[E[:,0]]-X[E[:,1]],axis=1)/S
g=csr_matrix((np.r_[w,w],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(X),len(X)))
roi=json.load(open(D/'flap-provenance0230.json'))['rows']
ids=np.unique(np.concatenate([z['sourceVertexIDs']for z in roi]))
diag=np.fromfile(Q/'diagnostic-30.f64','<f8').reshape(-1,18)
seed=ids[(diag[ids,5]/S<2)&~protected[ids]]
d=dijkstra(g,indices=seed,min_only=True)
pdist=dijkstra(g,indices=np.flatnonzero(protected),min_only=True)
def smooth(x):x=np.clip(x,0,1);return x*x*(3-2*x)
def read(p):return np.fromfile(p,'<f4').reshape(-1,3)
def stats(A):
 e=np.linalg.norm(A[E[:,0]]-A[E[:,1]],axis=1)/np.maximum(w*S,1e-30)
 T=A[F];T0=X[F];area=lambda z:np.linalg.norm(np.cross(z[:,1]-z[:,0],z[:,2]-z[:,0]),axis=1)/2
 area0=area(T0);ar=area(T)/np.maximum(area0,1e-30)
 return e,ar
def report(e,a):return {'edgeMax':float(e.max()),'edgeOver2':int((e>2).sum()),'edgeBelowHalf':int((e<.5).sum()),'areaMax':float(a.max()),'areaOver2':int((a>2).sum()),'areaBelowHalf':int((a<.5).sum())}
data=[]
# Compare same-mask strength and freeze contact witness vertices across both measured poses.
bad=set()
for angle in (30,60):
 stock=json.load(open(D/f'contacts-stock-{angle}/receipt.json'))
 local=json.load(open(D/f'contacts-local-12-{angle}/receipt.json'))
 for u,v in zip(stock['rows'],local['rows']):
  A0={tuple(z[:2])for z in u['newWitnesses']};B0={tuple(z[:2])for z in v['newWitnesses']}
  for i,j in B0-A0:bad.update(map(int,F[i]))
bad=np.array(sorted(bad),int)
bd=dijkstra(g,indices=bad,min_only=True)
for rad,strength,freeze in [(121,.25,False),(122,.5,False),(123,.75,False),(124,1,True),(125,.75,True),(126,.5,True)]:
 mask=(1-smooth((d-2)/10))*smooth(pdist/3)*strength;mask[protected]=0
 if freeze:mask*=smooth(bd/4);mask[bad]=0
 mask.astype('<f4').tofile(D/f'local-mask-{rad}.f32')
 rows=[]
 for a in [0,1.25,30,60,90]:
  V=read(Q/f'v59TrapUpper-{a:g}.f32');B=read(Q/f'base-{a:g}.f32')
  P=(V.astype(float)+(B.astype(float)-V)*mask[:,None]).astype('<f4');assert np.array_equal(P[protected],V[protected]);P.tofile(D/f'local-{rad}-{a:g}.f32')
  ev,av=stats(V.astype(float));ec,ac=stats(P.astype(float))
  row={'angle':a,'stock':report(ev,av),'candidate':report(ec,ac),'newEdgeOver2':int(((ev<=2)&(ec>2)).sum()),'newEdgeBelowHalf':int(((ev>=.5)&(ec<.5)).sum()),'newAreaOver2':int(((av<=2)&(ac>2)).sum()),'newAreaBelowHalf':int(((av>=.5)&(ac<.5)).sum()),'maxChangeMm':float(np.linalg.norm(P.astype(float)-V,axis=1).max()/S),'sha':H(P.tobytes())}
  if a in [30,60]:
   j,k=(0,1)if a==30 else(8,9);c=r['frames'][j]['camera'];box=(335,157,403,203);x0,y0,x1,y1=box
   img=np.asarray(Image.open(A/f'ablation-{j}.png').convert('RGBA'));hid=np.asarray(Image.open(A/f'ablation-{k}.png').convert('RGBA'));bg=img[30,700,:3].astype(int);fg=lambda z:np.any(np.abs(z.astype(int)-bg)>4,axis=2)
   flap=fg(img[y0:y1,x0:x1,:3])&~fg(hid[y0:y1,x0:x1,:3]);I,_=raster(project(P,c),F,box)
   row['removedCpuOriginalAblationPixels']=int((flap&(I<0)).sum());row['originalFlapPixels']=int(flap.sum())
  rows.append(row)
 data.append({'radiusMm':rad,'strength':strength,'freeze':freeze,'maskSHA':H(mask.astype('<f4').tobytes()),'nonzero':int((mask>0).sum()),'fullyAttenuated':int((mask==1).sum()),'rows':rows})
out={'scope':__doc__,'protected':int(protected.sum()),'protectedSHA':H(protected.tobytes()),'seeds':seed.tolist(),'sourceRestSHA':H(X.astype('<f4').tobytes()),'sourceFacesSHA':H(F.tobytes()),'candidates':data,'releaseReady':False}
(D/'local-trap-mask-strength0230.json').write_text(json.dumps(out,indent=2));print('protected',protected.sum(),'seeds',len(seed))
for v in data:
 print(v['radiusMm'],v['nonzero'],v['fullyAttenuated'],[(x['angle'],round(x['candidate']['edgeMax'],2),x.get('removedCpuOriginalAblationPixels'),x['newEdgeOver2'],x['newAreaOver2'],x['newAreaBelowHalf'])for x in v['rows']])
