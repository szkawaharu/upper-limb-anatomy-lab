"""Independent exact direct/linear raw topology render, shape and sampled bone contact comparison.
No absolute or continuous collision/material/clinical/physical-device qualification."""
import sys,io,zipfile,json,gzip,base64,hashlib,os
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw
import vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
R=Path('research');OUT=Path('test-results/v077-raw-direct-review-0530');OUT.mkdir(parents=True,exist_ok=True);s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
def archive(p,sha):
 b=Path(p).read_bytes();assert H(b)==sha;return zipfile.ZipFile(io.BytesIO(b))
def get(z,n):
 k=[x for x in z.namelist() if x.rsplit('/',1)[-1]==n];assert len(k)==1,n;return z.read(k[0])
def pack(name):
 m=json.loads((R/f'v077-20261229-0500-{name}-manifest.json').read_text());a=[]
 for p in m['parts']:
  b=(R/p['name']).read_bytes();assert H(b)==p['sha256'];a.append(b)
 b=b''.join(a);assert H(b)==m['sha256'];return b
A=archive(sys.argv[1],'df7a2c0f157182218085b6e6591988d55ba706d2428cf078e5f1410cc29b1f39');O=archive(sys.argv[2],'1130c607a8446bd8e138d6a38eb9972b952d7f7ee9948fa523fc7ac23fe38e30')
rawrec=get(A,'receipt.json');r=json.loads(rawrec);orig=json.loads(get(O,'receipt.json'));assert r['complete']and not r['errors']
Z=zipfile.ZipFile(io.BytesIO(pack('topology')));L=json.loads(gzip.decompress(pack('lift')))['rows'];AT=Path(os.environ.get('ATLAS_CACHE','/tmp/upper-limb-atlas'))
def norm(x):return np.linalg.norm(x,axis=-1)
def area(X,F):return norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
def edges(F):return np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def volume(X,F):
 X=X-X.mean(0);return float(np.einsum('ij,ij->i',X[F[:,0]],np.cross(X[F[:,1]],X[F[:,2]])).sum()/6)
def bad(q):return np.maximum(.5-q,0)+np.maximum(q-2,0)
def shape(X,Q,F):
 ar=area(Q,F)/np.maximum(area(X,F),1e-20);E=edges(F);er=norm(Q[E[:,0]]-Q[E[:,1]])/np.maximum(norm(X[E[:,0]]-X[E[:,1]]),1e-20)
 return ar,er,{'areaBad':int((bad(ar)>0).sum()),'areaExcess':float(bad(ar).sum()),'edgeBad':int((bad(er)>0).sum()),'volumeRatio':volume(Q,F)/volume(X,F)}
class Bone:
 def __init__(self,fn,rig):
  reader=vtk.vtkSTLReader();reader.SetFileName(str(AT/fn));reader.Update();poly=vtk.vtkPolyData();poly.DeepCopy(reader.GetOutput());xyz=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);V=np.c_[-(xyz[:,0]+14),1.70/s+xyz[:,2]-1341,xyz[:,1]+72+.08/s];pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(V,deep=True));poly.SetPoints(pts);self.poly=poly
  self.d=vtk.vtkImplicitPolyDataDistance();self.d.SetInput(poly);self.rot=Rotation.from_quat(rig['q']);self.p=np.array(rig['p'])/s;self.rest=np.array(rig['rest'])/s;self.lo=V.min(0);self.hi=V.max(0)
 def pen(self,X,moving=True):
  Z=self.rot.inv().apply(X-self.p)+self.rest if moving else X;v=np.zeros(len(Z));ix=np.flatnonzero(((Z>=self.lo)&(Z<=self.hi)).all(1))
  for i in ix:v[i]=max(0,-self.d.EvaluateFunction(Z[i]))
  return v
def mag(a):
 x,g,b=a.astype(np.int16).transpose(2,0,1);return (x>1.5*g)&(b>1.5*g)&(x>65)&(b>65)&(abs(x-b)<.55*np.maximum(x,b))
def extent(m):
 y,x=np.where(m);return dict(pixels=int(m.sum()),xmin=int(x.min()),xmax=int(x.max()),ymin=int(y.min()),ymax=int(y.max()))
def diff(a,b):return int(np.any(a!=b,axis=2).sum())
def project(X,m):
 t=np.c_[X*s,np.ones(len(X))]@np.array(m['pv']).reshape(4,4);return (.5+.5*t[:,0]/t[:,3])*m['camera']['w']
out=Image.new('RGB',(1440,1040),'white');d=ImageDraw.Draw(out);result=[];pinrows=[]
for i,frame in enumerate(sorted(r['frames'],key=lambda x:x['elev'])):
 e=frame['elev'];p=next(x for x in orig['source']if x['elev']==e);meta=p['meta'];assert frame['prep']['bones']==meta['bones'];tags=['ordinary','stock','direct','linear','stock-shoulder','direct-shoulder','linear-shoulder','stock-chest','direct-chest','linear-chest','stock-return','ordinary-return']
 images={};hashes={}
 for tag in tags:
  b=get(A,f'{e}-{tag}.png');im=Image.open(io.BytesIO(b)).convert('RGB');im.load();images[tag]=np.array(im);hashes[tag]=H(b)
 assert diff(images['stock'],images['stock-return'])==0 and diff(images['ordinary'],images['ordinary-return'])==0
 row={'elev':e,'ordinaryReturnDiff':0,'stockReturnDiff':0,'images':hashes,'normalChanged':{k:diff(images['stock'],images[k])for k in ['direct','linear']},'shoulderExtent':{k:extent(mag(images[k+'-shoulder']))for k in ['stock','direct','linear']},'chestExtent':{k:extent(mag(images[k+'-chest']))for k in ['stock','direct','linear']},'muscles':[]}
 bones={k:Bone(fn,meta['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
 for id in ['v60DeltPost','v60PecAbd']:
  o=next(x for x in p['rows']if x['id']==id);c=next(x for x in frame['local']if x['id']==id);l=next(x for x in L if x['elev']==e and x['id']==id);z=np.load(io.BytesIO(Z.read(id+'-link.npz')));X=z['positionsMm'];F=z['faces'].astype(int);mapping=z['clusterIndices'];E=edges(F)
  w=get(O,o['weights']['file'].rsplit('/',1)[-1]);assert H(w)==o['weights']['sha']==l['baseWeightsSha'];wt=np.frombuffer(w,'<f4');pin=(wt[mapping]==0)|(wt[mapping]==1);assert int(pin.sum())==l['fixedRawCount']==c['fixedRaw']
  q0=base64.b64decode(l['positionsB64']);assert H(q0)==l['positionsSha'];Q={'lift':np.frombuffer(q0,'<f4').reshape(-1,3).astype(float)/s}
  for k in ['direct','linear']:
   b=get(A,f'{e}-{id}-{k}.f32');assert H(b)==c[k+'Sha'];Q[k]=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/s
  assert np.array_equal(Q['linear'][pin],Q['direct'][pin])
  samples=lambda V:np.r_[V,(V[E[:,0]]+V[E[:,1]])/2,V[F].mean(1)]
  Xs=samples(X);oldPen={k:b.pen(Xs,False)for k,b in bones.items()};old={k:shape(X,Y,F)for k,Y in Q.items()}
  baselineSamples=samples(Q['lift']);baseline={k:b.pen(baselineSamples)-oldPen[k]for k,b in bones.items()}
  rec={'id':id,'rawVertices':len(X),'faces':len(F),'fixedCount':int(pin.sum()),'fixedDirectVsLiftMm':float(norm(Q['direct'][pin]-Q['lift'][pin]).max()),'oldWeightSha':H(w),'poseRows':[]}
  for k,Y in Q.items():
   ar,er,zs=old[k];a0,e0,_=old['lift'];p1=samples(Y);zs['relativeAreaWorse']=int((bad(ar)>bad(a0)+1e-5).sum());zs['relativeEdgeWorse']=int((bad(er)>bad(e0)+1e-5).sum());zs['variant']=k;zs['extentPx']=float(project(Y,meta).min());zs['bone']={}
   for bn,b in bones.items():
    pn=b.pen(p1)-oldPen[bn];base=baseline[bn];zs['bone'][bn]={'samples':len(pn),'absoluteAddedOver.1mm':int((pn>.1).sum()),'maxAddedMm':float(pn.max()),'relativeNewOver.1mm':int(((pn>.1)&(base<=.1)).sum()),'relativeWorse':int((pn>np.maximum(.1,base)+1e-6).sum())}
   rec['poseRows'].append(zs)
  pinrows.append({'id':id,'elev':e,'weightSha':H(w),'fixedRawIndices':np.flatnonzero(pin).tolist(),'fixedOriginCount':int((wt[mapping]==0).sum()),'fixedInsertionCount':int((wt[mapping]==1).sum()),'fixedLiftPoseSha':l['positionsSha']})
  row['muscles'].append(rec)
 for j,tag in enumerate(['stock-shoulder','direct-shoulder','linear-shoulder','stock-chest','direct-chest','linear-chest']):
  mask=mag(images[tag]);yy,xx=np.where(mask);m=int(.012*images[tag].shape[0]);im=Image.fromarray(images[tag]).crop((max(0,int(xx.min())-m),max(0,int(yy.min())-m),min(images[tag].shape[1],int(xx.max())+m),min(images[tag].shape[0],int(yy.max())+m)));im.thumbnail((230,485));x=j*240;y=i*520;out.paste(im,(x+(230-im.width)//2,y+24));d.text((x+2,y+4),f'{e} {tag}',fill='black')
 result.append(row);print(json.dumps({k:v for k,v in row.items()if k!='images'},ensure_ascii=False),flush=True);(OUT/'receipt.json').write_text(json.dumps({'scope':__doc__,'sourceReceiptSHA':H(rawrec),'rows':result,'pins':pinrows,'complete':len(result)==2,'releaseReady':False},indent=2))
out.save(OUT/'raw-direct-review.jpg',quality=94)
