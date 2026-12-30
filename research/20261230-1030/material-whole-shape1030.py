"""Source-metric projective deformation of the two native meshes at static 87°.
Unlike edge-only ARAP, project each full 3x2 surface/material deformation
gradient by singular-value and area constraints. Soft feasible source
target, exact original owner pins and seams, linearized signed surface
volume. This is research; independent contact, visual, and continuous
verification is required before adopting any shape."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
R=Path('research');D=Path('../../work0800/results');O=Path('../../work0830/results');OUT=Path('../../work1030/results');P=Path('/tmp/native-lat-field0200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);assert H(L.tobytes())=='1d5b1a0147ed5c18ba65c52c246159f7c326a94a0e1f766b8c2d95926399a936'
labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];q=np.load('../results/serratus-native-repaired-870700.npz');SX=q['restF32'].astype(float)/S;G=q['faces'].astype(int);B=q['positionsF32'];C=q['classes'];nlat=len(L);orig=np.r_[L,B];p=Path('../../work0900/results/material-pixel-guard-7-4-0900.npz');assert H(p.read_bytes())=='0e18cfeef7cff2f91ca9eec65c9201f2c69ba983b712ba88f5e92c258d6735ba';z=np.load(p);raw=orig.copy();raw[z['index']]=z['position'];cur=raw.astype(float)/S;rest=np.r_[X,SX];Ffull=np.r_[F,G+nlat];labs=np.r_[labels,np.full(len(B),10)]
pins=rd('sourceIndex')[rd('pins')];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));owners=rd('owners');ambiguous=pins[owners==1];assert len(ambiguous)==38;fixed=set(map(int,pins[owners!=1]))
for k,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
fixed.update(np.flatnonzero(~np.isin(labels,[0,7,8,9])).tolist());fix=np.r_[np.isin(np.arange(nlat),list(fixed)),C!=0]
target=[];weight=[];large=[]
for k,x,y in [('v59Lat',X,cur[:nlat]),('v58Serratus',SX,cur[nlat:])]:
 z=np.load(O/f'{k}-pin-target-envelope0830.npz');w=np.load(D/f'{k}-stock-map0800.npz');t=(x+w['stockMotion']).astype(float)if k=='v59Lat'else z['target'].astype(float);a=np.clip(1-w['stockWeight']/.12,0,1);a=a*a*(3-2*a)*np.clip((.8-w['distance'])/.4,0,1)
 if k=='v59Lat':a[ambiguous]=1.;
 target.append(y+(t-y)*a[:,None]);weight.append(a);large.append(w['stockZero']&(N(y-x)>30))
target=np.concatenate(target);weight=np.concatenate(weight);large=np.concatenate(large)
def basis(x,f):
 t=x[f];a=t[:,1]-t[:,0];b=t[:,2]-t[:,0];l=N(a);u=a/np.maximum(l[:,None],1e-30);c=np.einsum('ij,ij->i',b,u);h=N(np.cross(a,b))/np.maximum(l,1e-30);assert l.min()>1e-8 and h.min()>1e-8
 # coefficients: gradient along source orthonormal in-plane axes.
 Q=np.stack([np.c_[-1/l,1/l,np.zeros(len(f))],np.c_[(c/l-1)/h,-c/(l*h),1/h]],axis=1)
 ar=l*h/2;return Q,ar
def jgrad(v,f,Q):
 return np.einsum('fkc,fcd->fdk',Q,v[f])
def measures(x,y,f,Q,ar,ctr):
 t=x[f];u=y[f];edge=N(u-u[:,[1,2,0]])/N(t-t[:,[1,2,0]]);area=N(np.cross(u[:,1]-u[:,0],u[:,2]-u[:,0]))/(ar*2);s=np.linalg.svd(jgrad(y,f,Q),compute_uv=False)
 v=y[f]-ctr;vol=float(np.einsum('ij,ij->i',v[:,0],np.cross(v[:,1],v[:,2])).sum()/6)
 return {'edgeBad':int(((edge<.5)|(edge>2)).sum()),'areaBad':int(((area<.5)|(area>2)).sum()),'directionBad':int(((s[:,0]>2)|(s[:,1]<.5)).sum()),'maxStretch':float(s[:,0].max()),'minStretch':float(s[:,1].min()),'volume':vol},s
def proj(s,near,iso):
 # Uniform area product cap/min in addition to singular spectrum ceiling.
 t=1+(s-1)*(1-iso);t=np.clip(t,.515,1.985)
 # Preserve orientation: positive singular values; product clamp by
 # scaling both without violating individual bounds, then one remaining.
 p=t[:,0]*t[:,1];corr=np.sqrt(np.clip(p,.515,1.985)/p);t=np.clip(t*corr[:,None],.515,1.985);p=t[:,0]*t[:,1]
 bad=p<.515;t[bad,0]=np.maximum(t[bad,0],.515/t[bad,1]);bad=p>1.985;t[bad,1]=np.minimum(t[bad,1],1.985/t[bad,0])
 # Near regularizer may use an optional inward reserve on already-bad faces,
 # but never widen existing acceptance bands.
 return t
print('variant released points',ambiguous[~fix[ambiguous]].tolist(),'retained coincident/fixed',ambiguous[fix[ambiguous]].tolist(),flush=True)
name=sys.argv[1];a=OUT/name;q=np.load(a);v=orig.copy();v[q['index']]=q['position'];assert np.array_equal(v[fix],raw[fix]);y=v.astype(float)/S;rows=[]
for k in np.unique(labs):
 f=Ffull[(labs[Ffull]==k).all(1)];Q,ar=basis(rest,f);ctr=rest[np.unique(f)].mean(0);a0,s0=measures(rest,cur,f,Q,ar,ctr);a1,s1=measures(rest,y,f,Q,ar,ctr);rv=measures(rest,rest,f,Q,ar,ctr)[0]['volume'];b0=(s0[:,0]>2)|(s0[:,1]<.5);b1=(s1[:,0]>2)|(s1[:,1]<.5);row={'part':int(k),'faces':len(f),'baseDirectionBad':int(b0.sum()),'newDirectionBad':int(b1.sum()),'addedDirection':int((b1&~b0).sum()),'removedDirection':int((b0&~b1).sum()),'edgeBad':a1['edgeBad'],'areaBad':a1['areaBad'],'volumeRatio':a1['volume']/rv if abs(rv)>1e-12 else None,'maxIncrementMm':float(N(y[labs==k]-cur[labs==k]).max())};rows.append(row)
r={'scope':'Independent exact prior and candidate F32 material direction, original edge/area, signed component surface volume, all fixed owner and seams exact; no continuous or contact acceptance','file':name,'sha':H(a.read_bytes()) if isinstance(a,Path) else H((OUT/name).read_bytes()),'rows':rows,'totals':{k:sum(r[k]for r in rows)for k in ['baseDirectionBad','newDirectionBad','addedDirection','removedDirection','edgeBad','areaBad']},'changedNodes':int(np.any(v!=raw,1).sum()),'fixedExact':True,'releaseReady':False}
(OUT/(name.removesuffix('.npz')+'-shape0900.json')).write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
