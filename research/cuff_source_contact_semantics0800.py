"""Source cuff fixed-contact semantics and independent measured donor footprints.
Same-bone common rigid motion versus different bone. Cross-specimen distances are diagnostics, not new anatomical pins."""
import numpy as np,json,zipfile,hashlib,gzip,io,vtk,trimesh
from pathlib import Path as P
from scipy.spatial import cKDTree
from vtk.util.numpy_support import vtk_to_numpy
R=P('research');OUT=P('test-results/v077-cuff-source-contact-0800');OUT.mkdir(parents=True,exist_ok=True);s=.00555
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
A=P('/tmp/cuff0800');M=json.load(open(R/'cuff-0730/manifest.json'));meta=json.load(open(R/'v077-20261229-0730-exact-source-field-tetra-manifest.json'));parts=[]
for k in meta['parts']:
 b=(R/k['name']).read_bytes();assert H(b)==k['sha256'];parts.append(b)
b=b''.join(parts);assert H(b)==meta['sha256'];Z=zipfile.ZipFile(io.BytesIO(b))
def data(n):
 m=M[n];b=gzip.decompress((R/'cuff-0730'/m['file']).read_bytes());assert H(b)==m['sha256'];return b
def world(v):return np.c_[-(v[:,0]+14),1.70/s+v[:,2]-1341,v[:,1]+72+.08/s]
ids={'supraspinatus':('FMA32544','435e107f780c542fe3e8160af4e91cc606b76db9'),'infraspinatus':('FMA32547','02dc631cc6312511db9824eee7f7667ec23f1f8c'),'teresMinor':('FMA32553','fb70bdfcf2355081b7e6d017a55da61acc1f629f'),'teresMajor':('FMA32551','6797c175d09a1f5b994887ba2e6b680e4c477b4b')}
sources={}
for n,(id,oid)in ids.items():
 p=A/(id+'.stl');b=p.read_bytes();assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()==oid;r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();v=world(vtk_to_numpy(r.GetOutput().GetPoints().GetData()).astype(float));f=vtk_to_numpy(r.GetOutput().GetPolys().GetData()).reshape(-1,4)[:,1:].astype(int)
 f0=np.frombuffer(data(n+'-faces.u32'),'<u4').reshape(-1,3).astype(int);assert np.array_equal(f,f0),('source order mismatch',n)
 q=np.load(io.BytesIO(Z.read(n+'-bindings.npz')));o=q['origin'];i=q['insertion'];assert len(o)==len(v)
 Y=np.frombuffer(data('0-'+n+'-harmonic-dqs.f32'),'<f4').reshape(-1,3).astype(float)/s
 sources[n]={'V':v,'F':f,'origin':o,'insertion':i,'DQS':Y}
m=json.load(open(R/'cuff-0730/minor-rest-manifest.json'));b=gzip.decompress((R/'cuff-0730/minor-source-rest.f64.gz').read_bytes());assert H(b)==m['rawSHA'];assert np.array_equal(np.frombuffer(b,'<f8').reshape(-1,3),sources['teresMinor']['V'])
body=json.load(open(R/'v077-20261229-0430-human-footprint-compare.json'));zz=A/'MeshFiles.zip';assert H(zz.read_bytes())==body['archiveSha256'];don=zipfile.ZipFile(zz)
names={'supraspinatus':('Supraspin_Scapula.obj','Supraspin_Humerus.obj',None),'infraspinatus':('Infraspin_Scapula.obj','Infraspin_Humerus.obj',None),'teresMinor':('TerMin_Scapula.obj','TeresMin_Humerus.obj',None),'teresMajor':('TeresMajor_Scapula.obj','TeresMajor_Humerus.obj',body['sameDonorHumerusAlignment']['teresMajorToCommon']['transform'])}
def apply(v,T):return T['scale']*(v@np.array(T['rotation']).T)+np.array(T['translation'])
def donor(n,bone,back=None):
 path='36-Homo-sapiens/'+n;raw=don.read(path);assert H(raw)==body['sourceHashes'][path]
 m=trimesh.load(io.BytesIO(raw),file_type='obj',process=False);v=np.array(m.vertices)
 if back is not None:v=apply(v,back)
 v=world(apply(v,body['boneFits'][bone]['proper']['transform']));return trimesh.Trimesh(vertices=v,faces=m.faces,process=False)
def nearest(m,pts):
 return np.concatenate([trimesh.proximity.closest_point(m,p)[1]for p in np.array_split(pts,max(1,int(np.ceil(len(pts)/150))))])
def stat(d):
 d=np.asarray(d);return {'n':len(d),'min':float(d.min()),'median':float(np.median(d)),'p95':float(np.quantile(d,.95)),'max':float(d.max()),'within2':int((d<=2).sum()),'within6':int((d<=6).sum()),'within8':int((d<=8).sum())}if len(d)else {'n':0}
footprints={};patches={}
for n,(o,i,bk)in names.items():
 P0=donor(o,'scapula');P1=donor(i,'humerus',bk);patches[n]=(P0,P1);q=sources[n];rows=[]
 for key,m in [('origin',P0),('insertion',P1)]:
  sel=q[key];d=nearest(m,q['V'][sel]);rows.append({'region':key,'mappedAreaMm2':float(m.area),'sourceProxyDistancesToMappedDonor':stat(d)})
 footprints[n]=rows;print('FOOTPRINT_DIAGNOSTIC',n,json.dumps(rows),flush=True)
T=sources['teresMinor'];X=T['V'];F=T['F'];C=np.fromfile(R/'v077-20261229-0730-minor-neo-dual-0.f32','<f4').reshape(-1,3).astype(float)/s
assert H((R/'v077-20261229-0730-minor-neo-dual-0.f32').read_bytes())=='ddc02e3378565850be8d86eea16313a340d1215c46343cbb0766be3ea81f397d'
def labels(q):
 o=q['origin'][q['F']].all(1);i=q['insertion'][q['F']].all(1);p=(q['origin']|q['insertion'])[q['F']].all(1)
 c=np.zeros(len(q['F']),int);c[p]=3;c[o]=1;c[i]=2;return c
def categorize(pairs,P0,P1,m0,m1):
 ij=np.asarray(sorted(pairs),int).reshape(-1,2);a=P0[ij[:,0]];b=P1[ij[:,1]];r={}
 for k,l in [(1,1),(1,2),(2,1),(2,2),(3,1),(3,2),(1,3),(2,3),(3,3)]:
  ok=(a==k)&(b==l)
  if ok.any():
   ii=ij[ok];u=np.unique(ii[:,0]);v=np.unique(ii[:,1]);row={'count':int(ok.sum()),'pairs':ii.tolist()}
   if k in [1,2]:row['minorFaceCentroidDonorDistance']=stat(nearest(m0[k-1],X[F[u]].mean(1)))
   if l in [1,2]:row['peerFaceCentroidDonorDistance']=stat(nearest(m1[l-1],q['V'][q['F'][v]].mean(1)))
   r[f'{k}-{l}']=row
 return r
rows=[]
for n in ['infraspinatus','teresMajor']:
 q=sources[n];G=q['F'];L0=labels(T);L1=labels(q);h0,u0,_=enumerate_pairs(X[F],q['V'][G]);h1,u1,_=enumerate_pairs(C[F],q['DQS'][G]);fixed0={ij for ij in h0 if L0[ij[0]] and L1[ij[1]]};fixed1={ij for ij in h1 if L0[ij[0]] and L1[ij[1]]}
 row={'peer':n,'sourcePairCount':len(h0),'posePairCount':len(h1),'sourceAllFixedBoth':len(fixed0),'poseAllFixedBoth':len(fixed1),'newAllFixedBoth':len(fixed1-fixed0),'removedAllFixedBoth':len(fixed0-fixed1),'unresolved':[len(u0),len(u1)],'sourceFixedGroups':categorize(fixed0,L0,L1,patches['teresMinor'],patches[n]),'poseFixedGroups':categorize(fixed1,L0,L1,patches['teresMinor'],patches[n]),'newFixedGroups':categorize(fixed1-fixed0,L0,L1,patches['teresMinor'],patches[n])}
 print('FIXED_SEMANTICS',json.dumps({k:v for k,v in row.items()if not k.endswith('Groups')}),flush=True)
 print('GROUPS',n,json.dumps({k:{j:{a:b for a,b in r.items()if a!='pairs'}for j,r in row[k].items()}for k in ['sourceFixedGroups','poseFixedGroups','newFixedGroups']}),flush=True);rows.append(row)
(OUT/'receipt.json').write_text(json.dumps({'scope':__doc__,'footprints':footprints,'rows':rows,'releaseReady':False},indent=2));print('OUTPUT',str(OUT/'receipt.json'),H((OUT/'receipt.json').read_bytes()),flush=True)
