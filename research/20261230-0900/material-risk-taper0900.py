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
from scipy.sparse.csgraph import dijkstra
R=Path('research');D=Path('../../work0800/results');O=Path('../../work0830/results');OUT=Path('../../work0900/results');P=Path('/tmp/native-lat-field0200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);assert H(L.tobytes())=='1d5b1a0147ed5c18ba65c52c246159f7c326a94a0e1f766b8c2d95926399a936'
labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];q=np.load('../results/serratus-native-repaired-870700.npz');SX=q['restF32'].astype(float)/S;G=q['faces'].astype(int);B=q['positionsF32'];C=q['classes'];nlat=len(L);orig=np.r_[L,B];p=D/'localarap-risk-revert-40800.npz';assert H(p.read_bytes())=='e11253d16540794582ad4796a6ebcdc70c24bae61c07a7890eca9ff2f2c774f7';z=np.load(p);raw=orig.copy();raw[z['index']]=z['position'];cur=raw.astype(float)/S;rest=np.r_[X,SX];Ffull=np.r_[F,G+nlat];labs=np.r_[labels,np.full(len(B),10)]
pins=rd('sourceIndex')[rd('pins')];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));fixed=set(map(int,pins))
for k,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
fixed.update(np.flatnonzero(~np.isin(labels,[0,7,8,9])).tolist());fix=np.r_[np.isin(np.arange(nlat),list(fixed)),C!=0]
target=[];weight=[];large=[]
for k,x,y in [('v59Lat',X,cur[:nlat]),('v58Serratus',SX,cur[nlat:])]:
 z=np.load(O/f'{k}-pin-target-envelope0830.npz');w=np.load(D/f'{k}-stock-map0800.npz');t=z['target'].astype(float);a=np.clip(1-w['stockWeight']/.12,0,1);a=a*a*(3-2*a)*np.clip((.8-w['distance'])/.4,0,1)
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
 t=1+(s-1)*(1-iso);t=np.clip(t,.505,1.995)
 # Preserve orientation: positive singular values; product clamp by
 # scaling both without violating individual bounds, then one remaining.
 p=t[:,0]*t[:,1];corr=np.sqrt(np.clip(p,.505,1.995)/p);t=np.clip(t*corr[:,None],.505,1.995);p=t[:,0]*t[:,1]
 bad=p<.505;t[bad,0]=np.maximum(t[bad,0],.505/t[bad,1]);bad=p>1.995;t[bad,1]=np.minimum(t[bad,1],1.995/t[bad,0])
 # Near regularizer may use an optional inward reserve on already-bad faces,
 # but never widen existing acceptance bands.
 return t
"""Restore exact baseline coordinates on new self/intermuscle/bone risk
triangles and taper on the original material graph. Independent shape and
contact checks still required; guards are not new anatomical attachments."""
part=int(sys.argv[1]);name=sys.argv[2];tag=name.removesuffix('.npz');p=OUT/name;q=np.load(p);Z=orig.copy();Z[q['index']]=q['position'];v=Z.astype(float)/S;I=np.flatnonzero(labs==part);mp=np.full(len(rest),-1,int);mp[I]=np.arange(len(I));f=mp[Ffull[(labs[Ffull]==part).all(1)]];x=rest[I];y=cur[I];d=v[I]-y;pin=fix[I];Q,ar=basis(x,f);ctr=x.mean(0);rv=measures(x,x,f,Q,ar,ctr)[0]['volume'];old,sold=measures(x,y,f,Q,ar,ctr);bad0=(sold[:,0]>2)|(sold[:,1]<.5);risk=set()
parts={str(k):Ffull[(labs[Ffull]==k).all(1)]for k in [0,7,8,9,10]}
for r in json.load(open(OUT/(tag+'-self-sheet0730.json')))['rows']:
 if 'part'in r:
  g=parts[r['part']]
  for k in ['nonadjacent','shared']:
   for a,b in r[k]['addedPairs']:risk.update(g[a].tolist());risk.update(g[b].tolist())
 else:
  a,b=[parts[j]for j in r['pair']]
  for i,k in r['addedPairs']:risk.update(a[i].tolist());risk.update(b[k].tolist())
cp=OUT/(tag+'-contact0900.json')
if cp.exists():
 for r in json.load(open(cp))['rows']:
  for a,b in r['addedPairs']:risk.update(F[a].tolist());risk.update((G[b]+nlat).tolist())
for r in json.load(open(OUT/(tag+'-stock-neighbors0730.json')))['rows']:
 for a,b in r['addedPairs']:risk.update(Ffull[a].tolist())
for r in json.load(open(OUT/(tag+'-bone0730.json')))['rows']:
 for k in ['restRelative','priorPoseRelative']:
  for i in r[k].get('violationIDs',[])+r[k].get('unresolvedIDs',[]):risk.update(Ffull[i].tolist())
risk=np.array(sorted(risk),int);risk=mp[risk];risk=risk[risk>=0];print('risk vertices',len(risk),flush=True)
e=np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);a,b=e.T;le=N(x[a]-x[b]);ma=coo_matrix((np.r_[le,le],(np.r_[a,b],np.r_[b,a])),shape=(len(x),len(x))).tocsr();dist=dijkstra(ma,indices=risk,min_only=True);rr=[]
for width in [.5,1.,2.,4.]:
 w=np.clip(dist/width,0,1);w=w*w*(3-2*w);z=y+d*w[:,None];z[risk]=y[risk];z[pin]=y[pin];z=(z*S).astype('<f4').astype(float)/S;assert np.array_equal(z[pin|np.isin(np.arange(len(x)),risk)],y[pin|np.isin(np.arange(len(x)),risk)]);m,s=measures(x,z,f,Q,ar,ctr);bad=(s[:,0]>2)|(s[:,1]<.5);p0=OUT/f'material-taper-{part}-{width:g}-0900.npz';whole=Z.copy();whole[I]=(z*S).astype('<f4');idx=np.flatnonzero(np.any(whole!=orig,1));np.savez_compressed(p0,index=idx.astype('<u4'),position=whole[idx],latCount=nlat);row={'widthMm':width,'riskVertices':len(risk),**m,'newDirection':int((bad&~bad0).sum()),'removedDirection':int((bad0&~bad).sum()),'volumeRatio':m['volume']/rv,'maxIncrementMm':float(N(z-y).max()),'changedNodes':int(np.any(z!=y,1).sum()),'file':p0.name,'candidateSHA':H(p0.read_bytes())};rr.append(row);print(json.dumps(row),flush=True)
(OUT/f'material-taper-{part}0900.json').write_text(json.dumps({'scope':__doc__,'base':name,'rows':rr,'releaseReady':False},indent=2))
