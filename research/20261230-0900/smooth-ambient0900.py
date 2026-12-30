"""Shared compact C2 ambient deformation, with support disjoint from all
stationary geometry and original owner/seam points. Fit the material ADMM
shape direction, not the impossible stock exact target. Continuous map is
injective when the conservative support-overlap Lipschitz bound <1, but
original discrete triangle chords still need independent contact tests."""
from pathlib import Path
import numpy as np,json,hashlib,sys,vtk,time
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
R=Path('research');D=Path('../../work0800/results');O=Path('../../work0830/results');OUT=Path('../../work0900/results');P=Path('/tmp/native-lat-field0200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);m=json.load(open(P/'manifest.json'))
def rd(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load('../results/serratus-native-repaired-870700.npz');Y=q['restF32'].astype(float)/S;G=q['faces'].astype(int);B=q['positionsF32'];C=q['classes'];nlat=len(L);orig=np.r_[L,B];raw=orig.copy();z=np.load(D/'localarap-risk-revert-40800.npz');raw[z['index']]=z['position'];cur=raw.astype(float)/S;rest=np.r_[X,Y];ff=np.r_[F,G+nlat];labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];labs=np.r_[labels,np.full(len(B),10)]
pins=rd('sourceIndex')[rd('pins')];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));fixed=set(map(int,pins))
for k,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
fixed.update(np.flatnonzero(~np.isin(labels,[0,7,8,9])).tolist());fix=np.r_[np.isin(np.arange(nlat),list(fixed)),C!=0]
p=OUT/'material-admm-7-free-0.0015-0-1280900.npz';assert H(p.read_bytes())=='b04d11f126fb9f5d3739e9c2d5ba3945bed57317850c801428ebb9f92348c659';z=np.load(p);v=orig.copy();v[z['index']]=z['position'];wanted=v.astype(float)/S-cur
# Both native muscles share one ambient field. Add soft directions from
# previous geodesic envelope only at meaningful serratus body-side region.
p0=np.load(O/'v58Serratus-pin-target-envelope0830.npz');p1=np.load(D/'v58Serratus-stock-map0800.npz');a=np.clip(1-p1['stockWeight']/.12,0,1);a=a*a*(3-2*a)*np.clip((.8-p1['distance'])/.4,0,1);wanted[nlat:]=(p0['target']-cur[nlat:])*a[:,None]*.25
spacing=float(sys.argv[1])if len(sys.argv)>1 else 8.;limit=float(sys.argv[2])if len(sys.argv)>2 else .4;ma=N(wanted)
cl=np.load(O/'root-clearance0830.npz');bone=cl['bone'].astype(float);pinDist=cKDTree(cur[fix]).query(cur)[0];active=(ma>1)&~fix&(bone>2.5)&(pinDist>2.5)
ids=np.flatnonzero(active);grid=np.floor(cur[ids]/spacing).astype(int);_,inv=np.unique(grid,axis=0,return_inverse=True);score=np.minimum(bone[ids],pinDist[ids])*(1+np.minimum(ma[ids],20)/10)
order=np.lexsort((-score,inv));first=np.r_[True,inv[order][1:]!=inv[order][:-1]];cent=ids[order[first]];centers=cur[cent];rad=np.minimum(np.minimum(bone[cent],pinDist[cent]),18.)*.88
# Distance from actual source center to every stationary muscle's exact posed
# triangles. Conservative radius; support entirely disjoint from them.
def poly(v,f):
 p=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(v),deep=True));p.SetPoints(pts);cells=vtk.vtkCellArray();cells.SetData(numpy_to_vtk(np.arange(0,3*(len(f)+1),3,dtype=np.int64),deep=True),numpy_to_vtk(np.ascontiguousarray(f,dtype=np.int64).ravel(),deep=True));p.SetPolys(cells);return p
def distances(v,f,k):
 low=v.min(0);hi=v.max(0);ix=np.flatnonzero(N(np.maximum(np.maximum(low-centers,centers-hi),0))<=rad/.88);p=poly(v,f);fn=vtk.vtkImplicitPolyDataDistance();fn.SetInput(p);u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(ix));fn.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(centers[ix]),deep=False),u);d=np.abs(vtk_to_numpy(u));rad[ix]=np.minimum(rad[ix],.88*d);print('radius guard',k,len(ix),int((rad>2.5).sum()),flush=True)
S0=Path('/tmp/stock-native0700');rr=json.load(open(S0/'receipt.json'));assert rr['allPassed'];pose=next(x for x in rr['poses']if x['angle']==87)
def get(root,f,dtype):
 b=(root/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
for r in rr['source']:
 k=r['id']
 if k in ['v59Lat','v58Serratus']:continue
 distances(get(S0,pose['files'][k],'<f4').astype(float)/S,get(S0/'reference',r['files']['faces'],'<u4'),k)
tr=np.load('../../work0730/results/trap87-corrected0730.npz');distances(tr['position'].astype(float)/S,tr['faces'],'correctedTrap')
keep=rad>2.5;cent=cent[keep];centers=centers[keep];rad=rad[keep];n=len(rad);print('centers',n,'radius quantiles',np.quantile(rad,[0,.25,.5,.75,1]),flush=True)
# compact Wendland C2, zero outside radius. Evaluate source material
# coincident points jointly; nonmoving pins cannot lie inside any support.
tree=cKDTree(cur);rs=[];cs=[];vs=[]
for j,(c,r)in enumerate(zip(centers,rad)):
 ids=np.array(tree.query_ball_point(c,r),int);t=N(cur[ids]-c)/r;w=np.maximum(1-t,0)**4*(4*t+1);ok=w>0;rs.extend(ids[ok]);cs.extend(np.full(ok.sum(),j));vs.extend(w[ok])
M=coo_matrix((vs,(rs,cs)),shape=(len(cur),n)).tocsr();assert not M[fix].data.any()
tri=rest[ff];ar=N(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]))/2;mass=np.bincount(ff.ravel(),weights=np.repeat(ar/3,3),minlength=len(cur));w=mass*(.15+2*np.clip(ma/5,0,1));A=M.T@diags(w)@M+diags(np.full(n,.1));coef=splu(A.tocsc()).solve(M.T@(w[:,None]*wanted))
# Each basis gradient norm <= 2.109375 / radius. Bound all overlapping
# supports per spatial cell by sum of these conservative row limits.
h=4.;org=np.floor((centers-rad[:,None]).min(0)/h)*h;top=np.ceil((centers+rad[:,None]).max(0)/h)*h;sh=np.round((top-org)/h).astype(int)+1;lo=np.floor((centers-rad[:,None]-org)/h).astype(int);hi=np.ceil((centers+rad[:,None]-org)/h).astype(int);csz=int(np.prod(sh))
# Per-cell overlap incidence. Use AABB bounds (overestimates actual supports).
rr0=[];cc0=[]
for j in range(n):
 aa=np.meshgrid(*[np.arange(lo[j,k],hi[j,k]+1)for k in range(3)],indexing='ij');flat=np.ravel_multi_index(tuple(a.ravel()for a in aa),sh);rr0.extend(flat);cc0.extend(np.full(len(flat),j))
K=coo_matrix((np.ones(len(rr0)),(rr0,cc0)),shape=(csz,n)).tocsr();Kc=K.tocsc()
def lipschitz(c):return float((K@(2.109375*N(c)/rad)).max(initial=0))
def project_lip(c):
 c=c.copy();v=K@(2.109375*N(c)/rad);scale=np.minimum(1,limit/np.maximum(v,1e-30))
 for j in range(n):c[j]*=scale[Kc.indices[Kc.indptr[j]:Kc.indptr[j+1]]].min(initial=1)
 return c
coef=project_lip(coef);print('Lipschitz bound',lipschitz(coef),'fit max',float(N(M@coef).max()),flush=True)
# Exact original shape metrics, including direction and component volume.
e=np.unique(np.sort(ff[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);le=N(rest[e[:,1]]-rest[e[:,0]]);t=rest[ff];aa=t[:,1]-t[:,0];bb=t[:,2]-t[:,0];la=N(aa);uu=aa/np.maximum(la[:,None],1e-30);along=np.einsum('ij,ij->i',bb,uu);he=N(np.cross(aa,bb))/np.maximum(la,1e-30);Q=np.stack([np.c_[-1/la,1/la,np.zeros(len(ff))],np.c_[(along/la-1)/he,-along/(la*he),1/he]],1)
def dirs(y):return np.linalg.svd(np.einsum('fkc,fcd->fdk',Q,y[ff]),compute_uv=False)
s0=dirs(cur);oldBad=(s0[:,0]>2)|(s0[:,1]<.5)
def stats(v):
 edge=N(v[e[:,1]]-v[e[:,0]])/le;a=N(np.cross(v[ff[:,1]]-v[ff[:,0]],v[ff[:,2]]-v[ff[:,0]]))/(2*ar);s=dirs(v);be=(edge<.5)|(edge>2);bf=(a<.5)|(a>2);b=(s[:,0]>2)|(s[:,1]<.5);return be,bf,b,b&~oldBad
rows=[]
# Iteratively remove support coefficients that create new absolute/directional
# shape errors. No geometry-only acceptance, independently audit exact contacts.
for it in range(12):
 v=cur+M@coef;v=(v*S).astype('<f4').astype(float)/S;assert np.array_equal(v[fix],cur[fix]);be,bf,b,new=stats(v);row={'iteration':it,'edgeBad':int(be.sum()),'areaBad':int(bf.sum()),'newDirection':int(new.sum()),'removedDirection':int((oldBad&~b).sum()),'activeCenters':int((N(coef)>0).sum()),'maxIncrementMm':float(N(v-cur).max()),'LipschitzBound':lipschitz(coef)};print(json.dumps(row),flush=True);rows.append(row)
 if not be.any()and not bf.any()and not new.any():break
 # damp basis on offending vertices and re-evaluate full material constraints.
 ids=np.unique(np.r_[e[be].ravel(),ff[bf|new].ravel()]);j=np.unique(M[ids].indices);coef[j]*=.35
# exact global signed component volumes
vols={}
for k in [0,7,8,9,10]:
 f=ff[(labs[ff]==k).all(1)];ctr=rest[np.unique(f)].mean(0)
 def vol(a):
  t=a[f]-ctr;return float(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6)
 vols[str(k)]=vol(v)/vol(rest)
z=(v*S).astype('<f4');idx=np.flatnonzero(np.any(z!=orig,1));p0=OUT/f'smooth-ambient-{spacing:g}-{limit:g}0900.npz';np.savez_compressed(p0,index=idx.astype('<u4'),position=z[idx],latCount=nlat);np.savez_compressed(OUT/f'smooth-ambient-{spacing:g}-{limit:g}-coeff0900.npz',centers=centers,radii=rad,coeff=coef,centerIndices=cent)
out={'scope':__doc__,'centers':n,'spacing':spacing,'limit':limit,'rows':rows,'volumes':vols,'candidate':p0.name,'candidateSHA':H(p0.read_bytes()),'releaseReady':False};(OUT/f'smooth-ambient-{spacing:g}-{limit:g}0900.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
