"""Combine independent candidate regions only at disjoint changed triangles.
All source pins/seams remain immutable; exact full contact/shape required."""
import numpy as np,json,hashlib
from pathlib import Path
R=Path('research');D=Path('../../work0730/results');O=Path('../results');P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;N=lambda x:np.linalg.norm(x,axis=-1)
m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;F=read('faces').astype(int).reshape(-1,3);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];q=np.load(O/'serratus-native-repaired-870700.npz');Y=q['restF32'].astype(float)/S;Q=q['positionsF32'];G=q['faces'].astype(int);nlat=len(L);xx=np.r_[X,Y];orig=np.r_[L,Q];ff=np.r_[F,G+nlat];zz=orig.copy();seedfile=D/'combined-guarded0730.npz';assert H(seedfile.read_bytes())=='3d2ce41c307e8c159aeb596fa4d8237f228de033fcea773c0bcf6e8531774e08';seed=np.load(seedfile);zz[seed['index']]=seed['position'];base=zz.copy()
idx=read('sourceIndex');pins=idx[read('pins')];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));fixed=set(pins.tolist())
for k,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
fixed.update((np.flatnonzero(q['classes']!=0)+nlat).tolist());fixed=np.array(sorted(fixed),int)
j=json.load(open(D/'frontier2-pair-0730.json'));rows=[r for r in j['rows'] if r.get('file')];selected=[];occupied=np.zeros(len(ff),bool);regions=set()
for r in sorted(rows,key=lambda r:(-r['removed'],r['maxMoveMm'])):
 audit=D/(Path(r['file']).stem+'-self-sheet0730.json')
 if not audit.is_file():continue
 rr=json.load(open(audit))
 if rr['candidateSHA']!=r['sha'] or len(rr['rows'])<5:continue
 if any((a['nonadjacent']['added'] or a['nonadjacent']['uncertainAfter'] or a['shared']['added']) if 'part' in a else (a['added'] or a['uncertainAfter']) for a in rr['rows']):continue
 if r['region'] in regions:continue
 p=D/r['file'];assert H(p.read_bytes())==r['sha'];q=np.load(p);trial=orig.copy();trial[q['index']]=q['position'];i=np.flatnonzero((trial!=base).any(1));f=np.isin(ff,i).any(1)
 if (f&occupied).any():continue
 assert not np.isin(i,fixed).any();zz[i]=trial[i];occupied|=f;regions.add(r['region']);selected.append(r)
assert np.array_equal(zz[fixed],orig[fixed]);z=zz.astype(float)/S
E=np.unique(np.sort(ff[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);er=N(z[E[:,1]]-z[E[:,0]])/N(xx[E[:,1]]-xx[E[:,0]]);ar=N(np.cross(z[ff[:,1]]-z[ff[:,0]],z[ff[:,2]]-z[ff[:,0]]))/N(np.cross(xx[ff[:,1]]-xx[ff[:,0]],xx[ff[:,2]]-xx[ff[:,0]]))
def vol(v,f,c):
 a=v[f]-c;return float(np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()/6)
v={}
for k,f in [(str(k),F[(labels[F]==k).all(1)])for k in (0,7,8,9)]+[('serratus',G+nlat)]:
 c=xx[np.unique(f)].mean(0);v[k]=vol(z,f,c)/vol(xx,f,c)
i=np.flatnonzero((zz!=orig).any(1));p=D/'combined-frontier2-0730.npz';np.savez_compressed(p,index=i.astype('<u4'),position=zz[i],latCount=nlat)
out={'scope':__doc__,'selected':[{k:r[k] for k in ['file','region','removed','maxMoveMm','sha']}for r in selected],'selectedGainSumNotProof':sum(r['removed']for r in selected),'changedVertices':len(i),'changedFaces':int((zz[ff]!=orig[ff]).any((1,2)).sum()),'extraChangedFaces':int(occupied.sum()),'edgeBad':int(((er<.5)|(er>2)).sum()),'faceBad':int(((ar<.5)|(ar>2)).sum()),'volumes':v,'maxMoveMm':float(N(z-orig.astype(float)/S).max()),'candidate':p.name,'sha':H(p.read_bytes()),'releaseReady':False};print(json.dumps(out,indent=2));(D/'combined-frontier2-0730.json').write_text(json.dumps(out,indent=2))
