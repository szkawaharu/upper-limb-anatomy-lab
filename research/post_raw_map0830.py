"""Exact native JS posterior 1mm-cluster reproduction and full original STL source weight transfer.
Use prior core2 fascia proxy cluster weights, not new anatomically measured pins.
No silent mesh component removal, no product candidate."""
from pathlib import Path as P
import numpy as np,json,hashlib,io,struct,zipfile,vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
R=P('research');O=P('test-results/v077-posterior-raw-map-0830');O.mkdir(parents=True,exist_ok=True);s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
rawPath=P('/tmp/post0830/FMA34684.stl');raw=rawPath.read_bytes();assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()=='c83b8831ee7355be09be6b7f4be8a12ac3c54090'
m=json.load(open(R/'v077-20261229-0530-restsafe-topology-manifest.json'));parts=[(R/x['name']).read_bytes()for x in m['parts']];assert all(H(z)==x['sha256']for z,x in zip(parts,m['parts']));b=b''.join(parts);assert H(b)==m['sha256'];red=np.load(io.BytesIO(b))
b=(R/'v077-20261229-0700-raw-core2-weights.f32').read_bytes();assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()=='9d808a3c4fdbfea3eeea9d71f92b1c767b99c274';rw=np.frombuffer(b,'<f4')
def world(a):
 return (-(a[0]+14)*s,1.70+(a[2]-1341)*s,(a[1]+72)*s+.08)
def key(p):return tuple(int(np.floor(x/s+.5))for x in p)
# JS iterative average via first triangle occurrence, 1mm grid and Math.round.
n=struct.unpack_from('<I',raw,80)[0];assert len(raw)==84+n*50
lookup={};verts=[];counts=[];faces=[];seen=set()
for i in range(n):
 tri=[]
 for j in range(3):
  p=world(struct.unpack_from('<fff',raw,96+i*50+j*12));k=key(p);ix=lookup.get(k)
  if ix is None:ix=len(verts);lookup[k]=ix;verts.append(list(p));counts.append(1)
  else:
   counts[ix]+=1;c=counts[ix];v=verts[ix]
   for a in range(3):v[a]+=(p[a]-v[a])/c
  tri.append(ix)
 if len(set(tri))==3:
  k=tuple(sorted(tri))
  if k not in seen:seen.add(k);faces.append(tri)
root=P('/tmp/post0830/p53');root=next(p.parent for p in root.rglob('receipt.json'));q=json.load(open(root/'receipt.json'))
fr=next(x for x in q['source']if x['elev']==0);a=next(x for x in fr['rows']if x['id']=='v60DeltPost')
def dat(k):
 x=a[k];b=(root/x['file']).read_bytes();assert H(b)==x['sha'];return b
x=np.asarray(verts,'<f4');f=np.asarray(faces,'<u4')
assert x.tobytes()==dat('rest') and f.tobytes()==dat('faces'),'cluster reproduction mismatch'
print('EXACT_NATIVE_CLUSTER',len(x),len(f),H(x.tobytes()),H(f.tobytes()),flush=True)
# Original VTK full source geometry vertex order is distinct; lookup exact native grid.
r=vtk.vtkSTLReader();r.SetFileName(str(rawPath));r.Update();a0=vtk_to_numpy(r.GetOutput().GetPoints().GetData()).astype(float);vp=np.asarray([world(a)for a in a0]);V=np.c_[-(a0[:,0]+14),1.70/s+a0[:,2]-1341,a0[:,1]+72+.08/s];F=vtk_to_numpy(r.GetOutput().GetPolys().GetData()).reshape(-1,4)[:,1:].astype(int)
mp=np.array([lookup[key(p)]for p in vp],int)
dd,nn=cKDTree(V).query(red['positionsMm']);assert dd.max()==0 and np.array_equal(mp[nn],red['clusterIndices'])
cw=np.full(len(x),np.nan,dtype='<f4')
for k,w in zip(red['clusterIndices'],rw):
 if np.isfinite(cw[k]):assert cw[k]==w
 cw[k]=w
# Some native clusters do not have a representative in the reduced rest-safe source.
# Restore the complete exact GPU core2 weight field instead of interpolating missing weights.
am=json.load(open(R/'v077-20261229-0700-archive-manifest.json'));bundle=next(x for x in am['bundles']if x['name']=='fascial-fields-101')
parts=[(R/x['name']).read_bytes()for x in bundle['parts']];assert all(H(a)==x['sha256']for a,x in zip(parts,bundle['parts']));packed=b''.join(parts);assert H(packed)==bundle['sha256']
zp=zipfile.ZipFile(io.BytesIO(packed));wn=next(x for x in zp.namelist()if P(x).name=='core2-weights.f32');wb=zp.read(wn);full=np.frombuffer(wb,'<f4').copy();assert len(full)==len(cw)
known=np.isfinite(cw);assert np.array_equal(full[known],cw[known]);missing=int((~known).sum());cw=full
print('EXACT_MISSING_CLUSTER_RESTORE',missing,H(wb),flush=True)
w=cw[mp];assert np.array_equal(w[nn],rw)
o=w==0;i=w==1
print('FULL_SOURCE_MASK',len(V),len(F),'origin',int(o.sum()),'insertion',int(i.sum()),'retained origin/insertion',int((rw==0).sum()),int((rw==1).sum()),'clusters',int((cw==0).sum()),int((cw==1).sum()),flush=True)
old=np.frombuffer(dat('weights'),'<f4');assert np.array_equal(old==1,cw==1), 'original insertion fixed mask changed'
# LBS plus dual-quaternion-like rigid interpolation via sign-consistent quaternion blend.
def pose(e):
 fr=next(x for x in q['source']if x['elev']==e);p=fr['meta']['bones'];r=[];ts=[];vals=[]
 for k in ['scapula','humerus']:
  b=p[k];Q=Rotation.from_quat(b['q']);t=np.array(b['p'])/s-Q.apply(np.array(b['rest'])/s);r.append(Q.as_quat());ts.append(t);vals.append(Q.apply(V)+t)
 L=(1-w[:,None])*vals[0]+w[:,None]*vals[1]
 # Hamilton product xyzw; dual components exactly representative of rigid transform.
 def mul(a,b):
  return np.r_[a[3]*b[:3]+b[3]*a[:3]+np.cross(a[:3],b[:3]),a[3]*b[3]-np.dot(a[:3],b[:3])]
 d=[.5*mul(np.r_[t,0],q)for t,q in zip(ts,r)]
 if np.dot(r[0],r[1])<0:r[1]=-r[1];d[1]=-d[1]
 qr=(1-w[:,None])*r[0]+w[:,None]*r[1];qd=(1-w[:,None])*d[0]+w[:,None]*d[1];n=np.linalg.norm(qr,axis=1);qr/=n[:,None];qd/=n[:,None]
 tr=2*np.stack([mul(b,np.r_[-a[:3],a[3]])[:3]for a,b in zip(qr,qd)])
 D=Rotation.from_quat(qr).apply(V)+tr;D[o]=vals[0][o];D[i]=vals[1][i]
 return L,D
rows=[];arch=(R/'v077-20261229-0700-raw-core2.f32').read_bytes();assert hashlib.sha1(f'blob {len(arch)}\0'.encode()+arch).hexdigest()=='fd9c2de03e843b8a3e780e391d883729238eebac';old101=np.frombuffer(arch,'<f4').reshape(-1,3).astype(float)/s
for e in [0,101]:
 L,D=pose(e)
 for mode,A in [('linear',L),('DQS',D)]:
  f=O/f'posterior-raw-core2-{mode}-{e}.f32';a=(A*s).astype('<f4');f.write_bytes(a.tobytes());row={'elev':e,'mode':mode,'sha256':H(a.tobytes())}
  if e==101:
   fix=(rw==0)|(rw==1);er=np.linalg.norm(A[nn][fix]-old101[fix],axis=1);row['priorReducedFixedMaxMm']=float(er.max());assert er.max()<.0001
  rows.append(row)
np.savez_compressed(O/'posterior-full-source.npz',positionsMm=V,faces=F,clusterIndices=mp,origin=o,insertion=i,weights=w,reducedToOriginal=nn)
out={'scope':__doc__,'clusterRestSha':H(x.tobytes()),'clusterFacesSha':H(np.asarray(faces,'<u4').tobytes()),'rawVertices':len(V),'rawFaces':len(F),'sourceOrigins':int(o.sum()),'sourceInsertions':int(i.sum()),'clusterOrigins':int((cw==0).sum()),'clusterInsertions':int((cw==1).sum()),'allClusterWeightsCovered':True,'originalInsertionMaskExact':True,'rows':rows,'releaseReady':False}
(O/'receipt.json').write_text(json.dumps(out,indent=2));print('RESULT',json.dumps(out),flush=True)
