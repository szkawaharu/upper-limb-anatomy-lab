"""Fixed scapula and four conforming displayed muscle surfaces versus
moving exact lower trapezius. Source reserve measured on closed raw
atlas lower surface. Same sampled source-to-posed correspondences.
Bone threshold .1 mm; muscle threshold .005 mm. No clinical/release."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,sys,time
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid0200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time();tag=sys.argv[1];P=D/(tag+'-part');q=json.load(open(P/'receipt.json'))
def rd(p,t,h):b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
def rr(fn,t,h):return rd(P/fn,t,q[h])
X=rr('lower-source-original.bin','<f8','sourceAtlasSHA');X=np.c_[-(X[:,0]+14),1.7/S+X[:,2]-1341,X[:,1]+72+.08/S];F0=rr('lower-source-faces.bin','<u4','sourceFacesSHA');Y=rr('lower-decoded.bin','<f8','decodedSHA')/S;F=rr('lower-faces.bin','<u4','facesSHA')
guide=json.load(open(G/'lower-localh8-guide0200.json'));vg=np.array([r['current']for r in guide['rows']]);pad=10.;lo=vg.min(0)-pad;hi=vg.max(0)+pad;data=[];meta=[]
def add(k,A,B,AF,thr):
 ii=np.flatnonzero(((A[AF].min(1)<=hi)&(A[AF].max(1)>=lo)).all(1))
 if not len(ii):return
 ids=np.unique(AF[ii]);E=np.unique(np.sort(AF[ii][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda v:np.vstack([v[ids],v[AF[ii]].mean(1),v[E].mean(1)])
 u=sample(B);v=sample(A);keep=((v>=lo)&(v<=hi)).all(1);u=u[keep];v=v[keep]
 if not len(v):return
 data.append((u,v,np.full(len(v),thr)));meta.append(dict(key=k,points=len(v),thresholdMm=thr,sourceSampleSHA=H(u.tobytes()),poseSampleSHA=H(v.tobytes())));print(k,len(v),flush=True)
# Fixed exact displayed upper and middle.
for k,t,prefix in [('upper','upper-contact-h3-bidirectional-b0130','trap'),('middle','middle-shoulder-gap-b0130-hybrid','middle')]:
 p=D/(t+'-part');r=json.load(open(p/'receipt.json'));U=rd(p/(prefix+'-source-mm.bin'),'<f8',r['sourceMmSHA']);V=rd(p/(prefix+'-decoded.bin'),'<f8',r['decodedSHA'])/S;FF=rd(p/(prefix+'-faces.bin'),'<u4',r['facesSHA']);add(k,V,U,FF,.005)
# Fixed deltoid source child coordinates from exact shared partition.
p=D/'shared-midpost-canonical-partition-h6-p000/shared-midpost-canonical-partition2100.npz';a=np.load(p);src=a['source'];faces=a['faces'];parents=a['parent'];ranges=json.load(open(D/'shared-midpost-canonical2100/manifest.json'))['ranges']
for v in ranges:
 k=v['id'];s,e,f0,f1=(v[n]for n in ['vertexStart','vertexEnd','faceStart','faceEnd']);mask=(parents>=f0)&(parents<f1);ix=np.union1d(np.arange(s,e),np.unique(faces[mask]));FF=np.searchsorted(ix,faces[mask]).astype('<u4');U=src[ix].astype(float)/S;p=D/'direct-broad-normal0000-parts';q0=next(x for x in json.load(open(p/'receipt.json'))['rows']if x['id']==k);V=rd(p/f'{k}-decoded.bin','<f8',q0['decodedSHA'])/S;assert H(FF.tobytes())==q0['facesSHA'];add(k,V,U,FF,.005)
# Same raw closed scapula as source and measured rigid pose.
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));a=next(x for x in atlas['verified']if x['id']=='FMA13395');f=Path('/tmp/atlas0530/FMA13395.stl');assert H(f.read_bytes())==a['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(f));reader.Update();o=reader.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];Fb=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
rr=json.load(open('/tmp/stock-midpoint0030/receipt.json'));r=next(x['meta']['bones']['scapula']for x in rr['poses']if x['angle']==135);B=Rotation.from_quat(r['q']).apply(V-np.array(r['rest'])/S)+np.array(r['p'])/S;add('scapula',B,V,Fb,.1)
RX=np.concatenate([x[0]for x in data]);RQ=np.concatenate([x[1]for x in data]);thr=np.concatenate([x[2]for x in data]);off=np.cumsum([0]+[len(x[0])for x in data])
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(X,F0)as M:ds,_,_,fs,_=M.query(RX,threads=4)
with nd.Mesh(Y,F)as M:d0,fi,bc,fl,_=M.query(RQ,threads=4)
reserve=np.maximum(-ds,0);a=np.maximum(-d0,0)-reserve;err=np.abs(np.linalg.norm(RQ-np.einsum('ij,ijk->ik',bc,Y[F[fi]]),axis=1)-np.abs(d0));assert err.max(initial=0)<1e-8
q0=dict(scope=__doc__,tag=tag,points=len(a),samples=meta,offsets=off.tolist(),sourceSampleSHA=H(RX.tobytes()),posedSampleSHA=H(RQ.tobytes()),moverBaseSHA=q['decodedSHA'],moverFaceSHA=q['facesSHA'],baselineAdverse=int((a>thr).sum()),uncertain=int(((fs!=0)|(fl!=0)).sum()),witnessResidualMm=float(err.max(initial=0)),releaseReady=False,seconds=time.time()-ts)
np.savez_compressed(G/'lower-localh8-reciprocal0200.npz',X=RX,Q=RQ,reserve=reserve,d0=d0,face=fi,bary=bc,flag=fl,sourceFlag=fs,threshold=thr);(G/'lower-localh8-reciprocal0200.json').write_text(json.dumps(q0,indent=2));print(q0['points'],q0['baselineAdverse'],q0['uncertain'])
