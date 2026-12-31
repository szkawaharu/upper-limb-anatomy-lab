"""Trace newly exposed pale reference pixels to the actual stock LAT
surface in the matched orthographic camera, then to nearest native source
triangle by stock-rest barycentrics. Compare exact decoded candidate patch
projection. A screen-space source correspondence diagnostic only, not
ground-truth tissue segmentation or anatomy."""
from pathlib import Path
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy,numpy_to_vtkIdTypeArray
from PIL import Image
from scipy.ndimage import binary_erosion
H=lambda b:hashlib.sha256(b).hexdigest();D=Path('../cull1030');R=Path('/tmp/stock-component1000');P=Path('/tmp/native-lat-field0200');G=Path('../grid1000');S=.00555
stock=json.load(open(R/'receipt.json'));assert stock['allPassed'];s=next(x for x in stock['source']if x['id']=='v59Lat');p=next(x for x in stock['poses']if x['angle']==90)
def rb(path,rec,dtype):
 b=(path/rec['name']).read_bytes();assert H(b)==rec['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
A=rb(R/'reference',s['files']['rest'],'<f4').astype(float);F=rb(R/'reference',s['files']['faces'],'<u4');B=rb(R,p['files']['v59Lat'],'<f4').astype(float)
M=json.load(open(P/'manifest.json'))
def rd(k):
 q=M['files'][k];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
X=rd('sourceFloat32').astype(float);F0=rd('faces').astype(int);labels=np.load('research/20261229-2330/native-lat-source2330.npz')['labels'];grp=np.where(labels==9,0,labels)
def loc(v,f):
 poly=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(v),deep=True));poly.SetPoints(pts);ca=vtk.vtkCellArray();ca.SetCells(len(f),numpy_to_vtkIdTypeArray(np.c_[np.full(len(f),3),f].astype(np.int64).ravel(),deep=True));poly.SetPolys(ca);l=vtk.vtkStaticCellLocator();l.SetDataSet(poly);l.BuildLocator();return l,poly
stockLoc,stockPoly=loc(B,F);srcLoc,srcPoly=loc(X,F0)
def bary(A,p):
 u=A[1]-A[0];v=A[2]-A[0];w=p-A[0];uu=u@u;uv=u@v;vv=v@v;dd=uu*vv-uv*uv;assert dd>0;b=(vv*(u@w)-uv*(v@w))/dd;c=(uu*(v@w)-uv*(u@w))/dd;return np.array([1-b-c,b,c])
def closest(L,x):
 v=[0.,0.,0.];c=vtk.reference(0);sub=vtk.reference(0);d=vtk.reference(0.);L.FindClosestPoint(x,v,c,sub,d);return np.array(v),int(c),float(d)**.5
receipt=json.load(open(D/'receipt.json'))
def im(n):return np.array(Image.open(D/n).convert('RGBA'))
def transform(cam):
 yaw=cam['yaw'];pitch=cam['pitch'];z=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)]);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);t=cam['zoom']/2;r=t*cam['w']/cam['h'];return np.array(cam['target']),x,y,z,r,t
def ray(cam,pix):
 target,x,y,z,r,t=transform(cam);i,j=pix;xx=(2*(i+.5)/cam['w']-1)*r;yy=(1-2*(j+.5)/cam['h'])*t;v=target+xx*x+yy*y
 return v+18*z,v-80*z
def project(cam,p):
 target,x,y,z,r,t=transform(cam);d=p-target;return np.array([(d@x/r+1)*cam['w']/2-.5,(1-d@y/t)*cam['h']/2-.5])
# Load exact chart fields and source partition evaluation identifiers.
variants={'fixed':G/'part90-fixed','slide':G/'part90-guarded-slide'}
selected={'fixed':json.load(open('research/20261231-1000/selected90-component-material1000.json'))['rows'][0],'slide':json.load(open('research/20261231-1000/guarded-selected90-material1000.json'))['rows'][0]}
# Evaluate native-source point directly in its chart field via exact source
# tetra weights, numerical diagnostic projection only.
import importlib.util
spec=importlib.util.spec_from_file_location('grid',Path('research/20261231-1000/component-grid1000.py'));gm=importlib.util.module_from_spec(spec);spec.loader.exec_module(gm)
fields={}
for mode,q in selected.items():
 f={}
 for r in q['fields']:
  n=G/r['file'];assert H(n.read_bytes())==r['fileSHA'];z=np.load(n);assert H(z['field'].tobytes())==r['fieldSHA'];f[r['group']]=z
 fields[mode]=f
def candidate(mode,group,p):
 if group not in fields[mode]:return p
 q=fields[mode][group];j,w=gm.weights(p.reshape(1,3)/S,q['lo'],q['n'],float(q['step']));return np.einsum('ij,ijk->ik',w,q['field'][j])[0]*S
rows=[];samples=[]
for view in ['oblique','default315','lateral']:
 cam=next(q['r']['camera']for q in receipt['boneReferences']if q['view']==view);bone=im(f'bone-{view}.png');stockIm=im(f'stock-{view}.png');rgb=bone[:,:,:3].astype(int)
 pale=(rgb[:,:,0]>=rgb[:,:,1])&(rgb[:,:,1]>=rgb[:,:,2])&(rgb[:,:,0]>65)&(rgb[:,:,1]>45)&(rgb[:,:,0]-rgb[:,:,1]<45);mask=binary_erosion(pale,structure=np.ones((3,3),bool))
 if view=='oblique':
  roi=np.zeros_like(mask);roi[270:620,195:480]=True;mask &= roi
 elif view=='lateral':
  roi=np.zeros_like(mask);roi[260:620,190:500]=True;mask &= roi
 base=mask&np.all(bone==stockIm,axis=2)
 for mode in ['fixed','slide']:
  image=im(f'{view}-{mode}-normal.png');new=mask&np.all(bone==image,axis=2)&~base
  # Interior of changed patch, deterministic evenly spaced pixel sampling.
  er=binary_erosion(new,structure=np.ones((3,3),bool));idx=np.argwhere(er);idx=idx[(idx[:,0]%4==0)&(idx[:,1]%4==0)]
  hits=[];miss=0
  for j,i in idx:
   a,b=ray(cam,[i,j]);t=vtk.reference(0.);xyz=[0.,0.,0.];pc=[0.,0.,0.];sub=vtk.reference(0);cell=vtk.reference(0)
   if not stockLoc.IntersectWithLine(a,b,1e-9,t,xyz,pc,sub,cell):miss+=1;continue
   k=int(cell);w=bary(B[F[k]],np.asarray(xyz));assert w.min()>-1e-6 and w.max()<1+1e-6
   rest=w@A[F[k]];native,face,d=closest(srcLoc,rest);group=int(grp[F0[face,0]]);assert np.all(grp[F0[face]]==group)
   # Validate projection to the original ray center even before candidate.
   assert np.linalg.norm(project(cam,np.asarray(xyz))-[i,j])<1e-5
   pose=candidate(mode,group,native);px=project(cam,pose);delta=px-np.array([i,j]);hits.append({'xy':[int(i),int(j)],'stockTriangle':k,'nativeTriangle':face,'group':group,'sourceDistanceMm':float(d/S),'poseDifferenceMm':float(np.linalg.norm(pose-np.asarray(xyz))/S),'screenDeltaPx':delta.tolist(),'screenDistancePx':float(np.linalg.norm(delta)),'nativePoint':native.tolist(),'stockPosePoint':xyz})
  rows.append({'view':view,'mode':mode,'newExposedPixels':int(new.sum()),'sampleInterior':len(idx),'stockLATRayHits':len(hits),'misses':miss,'groupCounts':{str(k):sum(h['group']==k for h in hits)for k in sorted(set(h['group'] for h in hits))},'medianSourceDistanceMm':float(np.median([h['sourceDistanceMm']for h in hits])) if hits else None,'maxSourceDistanceMm':max((h['sourceDistanceMm']for h in hits),default=None),'medianScreenDistancePx':float(np.median([h['screenDistancePx']for h in hits]))if hits else None,'medianPoseDifferenceMm':float(np.median([h['poseDifferenceMm']for h in hits]))if hits else None})
  samples+= [{'view':view,'mode':mode,**h}for h in hits]
out={'scope':__doc__,'rows':rows,'samples':samples,'releaseReady':False};(D/'visible-correspondence1030.json').write_text(json.dumps(out,indent=2));print(rows)
