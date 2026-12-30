"""Source-space graph Dirichlet harmonic displacement relative to bone-weighted
base, hard original/proximate native owner protection; diagnostic sampled poses.
No attachment relocation or clinical/release acceptance."""
from pathlib import Path
import json,numpy as np
from scipy.sparse import csr_matrix,diags
from scipy.sparse.csgraph import dijkstra
from scipy.sparse.linalg import splu
from PIL import Image
D=Path('work0230trap');Q=Path('/tmp/trap-field-diagnostic0230')
exec(Path(D/'local-trap-mask0230.py').read_text().split('data=[]')[0])
# Use all free vertices on exact visible source faces with extreme native edge stretch.
edges=[]
for a in [30,60]:
 V=read(Q/f'v59TrapUpper-{a:g}.f32').astype(float);ev,_=stats(V);edges.extend(E[(ev>4)&np.isin(E,ids).any(1)].ravel())
seed=np.array(sorted(set(map(int,edges))-set(np.flatnonzero(protected))),int)
d=dijkstra(g,indices=seed,min_only=True)
wgt=1/np.maximum(w,.05)
G=csr_matrix((np.r_[wgt,wgt],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(X),len(X)));L=diags(np.asarray(G.sum(1)).ravel())-G
rows=[]
for rad in [6,12,20]:
 move=(d<rad)&~protected;mv=np.flatnonzero(move);fixed=np.flatnonzero(~move);LL=L[mv][:,mv].tocsc();rhs=L[mv][:,fixed];solver=splu(LL)
 rs=[]
 for a in [0,1.25,30,60,90]:
  V=read(Q/f'v59TrapUpper-{a:g}.f32');B=read(Q/f'base-{a:g}.f32');disp=V.astype(float)-B.astype(float);P=V.copy();sol=solver.solve(-rhs@disp[fixed]);P[mv]=(B[mv]+sol).astype('<f4');assert np.array_equal(P[protected],V[protected]);P.tofile(D/f'harmonic-{rad}-{a:g}.f32')
  ev,av=stats(V.astype(float));ec,ac=stats(P.astype(float));row={'angle':a,'sha':H(P.tobytes()),'stock':report(ev,av),'candidate':report(ec,ac),'newEdgeOver2':int(((ev<=2)&(ec>2)).sum()),'newEdgeBelowHalf':int(((ev>=.5)&(ec<.5)).sum()),'newAreaOver2':int(((av<=2)&(ac>2)).sum()),'newAreaBelowHalf':int(((av>=.5)&(ac<.5)).sum()),'maxChangeMm':float(np.linalg.norm(P.astype(float)-V,axis=1).max()/S)}
  if a in [30,60]:
   j,k=(0,1)if a==30 else(8,9);c=r['frames'][j]['camera'];box=(335,157,403,203);x0,y0,x1,y1=box
   img=np.asarray(Image.open(A/f'ablation-{j}.png').convert('RGBA'));hid=np.asarray(Image.open(A/f'ablation-{k}.png').convert('RGBA'));bg=img[30,700,:3].astype(int);fg=lambda z:np.any(np.abs(z.astype(int)-bg)>4,axis=2);flap=fg(img[y0:y1,x0:x1,:3])&~fg(hid[y0:y1,x0:x1,:3]);I,_=raster(project(P,c),F,box)
   row['removedCpuOriginalAblationPixels']=int((flap&(I<0)).sum())
  rs.append(row)
 rows.append({'radiusMm':rad,'moved':len(mv),'rows':rs})
(D/'harmonic-trap0230.json').write_text(json.dumps({'scope':__doc__,'seeds':seed.tolist(),'candidates':rows,'releaseReady':False},indent=2))
for z in rows:print(z['radiusMm'],z['moved'],[(x['angle'],round(x['candidate']['edgeMax'],1),x.get('removedCpuOriginalAblationPixels'),x['newEdgeOver2'],x['newAreaOver2'],x['newAreaBelowHalf'])for x in z['rows']])
