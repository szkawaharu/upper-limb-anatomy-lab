"""Audit original owner-pin source geometry, distances to exact pinned atlas
bone triangles (unsigned closest-point, not a determination of anatomical
attachment). Do not modify pins; prior model owner versus original stock
weights and nearest bone are separate facts."""
from pathlib import Path
import numpy as np,json,hashlib,re,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
R=Path('research');D=Path('../../work0800/results');O=Path('../../work0830/results');P=Path('/tmp/native-lat-field0200');S=.00555;s=S;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();AT=Path('/tmp/atlas0530')
m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;idx=read('sourceIndex');pin=idx[read('pins')];own=read('owners');k=pin[own==1];lab=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];labels=lab[k];q=np.load('../results/serratus-native-repaired-870700.npz');G=q['restF32'].astype(float)/S;cl=q['classes'];si=np.flatnonzero(cl==2);pts=np.r_[X[k],G[si]]
atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids0={r['id']:r for r in atlas['verified']};assert atlas['allPassed']
bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'))
bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones.update({r['id']:r['file']for r in man});assert len(bones)==82
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
ds=np.full((len(pts),len(bones)),np.inf);names=list(bones)
for i,(name,fn) in enumerate(bones.items()):
 data=(AT/fn).read_bytes();rr=ids0[fn[:-4]];assert H(data)==rr['sha256'] and hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==rr['gitBlobSha1']
 b=Bone(fn,identity);d=N(np.maximum(np.maximum(b.lo-pts,pts-b.hi),0));sel=np.flatnonzero((d<=ds[:,:i].min(1)) if i else np.ones(len(d),bool))
 # for audit of assigned owner plus bone structures within 20mm get exact distances; other bones need only closest search
 if i==0:sel=np.arange(len(pts))
 else:sel=np.flatnonzero((d<=ds[:,:i].min(1))|(d<20))
 if len(sel):
  loc=vtk.vtkStaticCellLocator();loc.SetDataSet(b.poly);loc.BuildLocator()
  for j in sel:
   x=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);d2=vtk.reference(0.);loc.FindClosestPoint(pts[j],x,cell,sub,d2);ds[j,i]=np.sqrt(float(d2))
near=ds.argmin(1);sc=ds[:,names.index('scapula')];rb=np.array([i for i,n in enumerate(names) if n.startswith('R') and n[1:].isdigit()]);rbn=rb[ds[:,rb].argmin(1)];quant=lambda a:np.quantile(a[np.isfinite(a)],[0,.1,.5,.9,.99,1]).tolist()if np.isfinite(a).any() else[]
rows=[]
for name,sl in [('v59Lat',slice(0,len(k))),('v58Serratus',slice(len(k),len(pts)))]:
 sn=sc[sl];n=near[sl];d=ds[sl];rbc=d[:,rb].min(1);row={'muscle':name,'scapulaOwners':len(sn),'scapulaDistanceMm':quant(sn),'scapulaLessThanHalfMm':int((sn<=.5).sum()),'scapulaLessThan2Mm':int((sn<=2).sum()),'scapulaGreaterThan5Mm':int((sn>5).sum()),'closestBoneCounts':{names[i]:int((n==i).sum())for i in sorted(set(n))},'ribCloserThanScapula':int((rbc<sn).sum()),'closestBoneDistanceMm':quant(d.min(1)),'ribDistanceWhereExactMm':quant(rbc),'ribExactCount':int(np.isfinite(rbc).sum())};rows.append(row);print(json.dumps(row),flush=True)
np.savez_compressed(O/'pin-anatomical-source0830.npz',latIndex=k,latSheet=labels,serrIndex=si,points=pts,bones=np.array(names),distance=ds,closest=near)
(O/'pin-anatomical-source0830.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
