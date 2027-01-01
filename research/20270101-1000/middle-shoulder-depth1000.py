"""Independent exact-decoded middle H2 baseline vs candidate measured135. Forward changed surface and reciprocal full envelope for 82 bones, all16 stock muscles and the separate same-body upper candidate. Sample-level only."""
from pathlib import Path
import numpy as np,json,hashlib,sys,re,importlib.util,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');R=Path('/tmp/stock-midpoint0030');Q=Path('research/20270101-1000');S=.00555;tag=sys.argv[1];angle=float(sys.argv[2])if len(sys.argv)>2 else 135.;H=lambda b:hashlib.sha256(b).hexdigest()
def load(tag):
 p=D/(tag+'-part');q=json.load(open(p/'receipt.json'))
 def rd(k,t,h,dim=3):b=(p/f'middle-{k}.bin').read_bytes();assert H(b)==q[h];return np.frombuffer(b,t).reshape(-1,dim)
 return rd('decoded','<f8','decodedSHA')/S,rd('faces','<u4','facesSHA'),rd('source-mm','<f8','sourceMmSHA'),rd('source-original','<f8','sourceSHA'),rd('source-faces','<u4','sourceFacesSHA'),q
A,F,X,X0,F0,r=load('middle-shoulder-h2-base1000');B,F1,X1,X01,F01,r1=load(tag);assert np.array_equal(F,F1)and np.array_equal(X,X1)and np.array_equal(X0,X01)and np.array_equal(F0,F01)and r1['ownerFloat32Exact']
changed=np.any(A!=B,axis=1);affected=F[changed[F].any(1)];assert len(affected)>0
def samplers(F):
 I=np.unique(F);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);return I,E,F
def samples(V,idx):
 I,E,F=idx;return np.vstack([V[I],V[E].mean(1),V[F].mean(1)])
idx=samplers(affected);sx=samples(X,idx);a=samples(A,idx);b=samples(B,idx);lo=np.minimum(A.min(0),B.min(0))-.1;hi=np.maximum(A.max(0),B.max(0))+.1
ns=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(ns);ns.loader.exec_module(nd)
atlas={a['id']:a for a in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({a['id']:a['file']for a in mm});assert len(bones)==82
sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==angle);rig=pose['meta']['bones'];assert rig['clavicle']==next(x for x in sr['poses']if x['angle']==135)['meta']['bones']['clavicle'];assert angle==135 and r1['ownerFloat32Exact'] and r1['virtualOwnerFloat32Exact'];X0=X[:len(X0)];ownerWeight=np.fromfile('/tmp/stock-component1000/reference/v59TrapMiddle-weights.bin','<f4');parent=np.fromfile(D/'neighbor-raw1430/v59TrapMiddle-parent.bin','<u4');owner=ownerWeight[parent]==1;assert owner.sum()==276 and np.array_equal(A[:len(owner)][owner],B[:len(owner)][owner])

def row(label,kind,d0,d1,ds,f0,f1,fs,limit):
 reserve=np.maximum(-ds,0);p=np.maximum(-d0,0)-reserve;q=np.maximum(-d1,0)-reserve;bad0=((f0!=0)&(abs(d0)>1e-6))|((fs!=0)&(abs(ds)>1e-6));bad1=((f1!=0)&(abs(d1)>1e-6))|((fs!=0)&(abs(ds)>1e-6));inc=q-np.maximum(p,limit)
 return dict(mesh=label,direction=kind,points=len(q),baseAdverse=int((p>limit+1e-6).sum()),candidateAdverse=int((q>limit+1e-6).sum()),newOrWorsened=int((inc>1e-6).sum()),uncertainBase=int(bad0.sum()),uncertainCandidate=int(bad1.sum()),newUncertain=int((bad1&~bad0).sum()),maxWorseningMm=float(inc.max(initial=0)),limitMm=limit)
rows=[]
def zero(label,kind,threshold):
 return row(label,kind,*[np.empty(0)for _ in range(6)],threshold)
def query(M,P):d,_,_,f,_=M.query(P,threads=3);return d,f
with nd.Mesh(X0,F0)as srcUpper,nd.Mesh(A,F)as baseUpper,nd.Mesh(B,F)as candUpper:
 def check(name,rest,Mf,posed,threshold,rot,bp,br):
  inv=lambda x:rot.inv().apply(x-bp)+br if rot is not None else x
  a0,b0=inv(a),inv(b);MR=rest if rot is not None else posed
  rlo=MR.min(0)-threshold;rhi=MR.max(0)+threshold
  sel=np.flatnonzero((((a0>=rlo)&(a0<=rhi)).all(1))|(((b0>=rlo)&(b0<=rhi)).all(1)))
  if len(sel):
   with nd.Mesh(rest,Mf)as sM:ds,fs=query(sM,sx[sel])
   with nd.Mesh(MR,Mf)as mM:d0,f0=query(mM,a0[sel]);d1,f1=query(mM,b0[sel])
   rr=row(name,'upperForwardChanged',d0,d1,ds,f0,f1,fs,threshold)
  else:rr=zero(name,'upperForwardChanged',threshold)
  rows.append(rr)
  # For full reciprocal coverage, sample all actual neighbor triangles with
  # AABB overlap with the whole upper mesh envelope; original same topology.
  pick=np.flatnonzero(((posed[Mf].min(1)<=hi)&(posed[Mf].max(1)>=lo)).all(1));ff=Mf[pick]
  if len(ff):
   ii=samplers(ff);p0=samples(posed,ii);s0=samples(rest,ii);ii0=np.flatnonzero(((p0>=lo)&(p0<=hi)).all(1));p0=p0[ii0];s0=s0[ii0]
   if len(p0):
    ds,fs=query(srcUpper,s0);d0,f0=query(baseUpper,p0);d1,f1=query(candUpper,p0);rr=row(name,'reciprocalFullUpperEnvelope',d0,d1,ds,f0,f1,fs,threshold)
   else:rr=zero(name,'reciprocalFullUpperEnvelope',threshold)
  else:rr=zero(name,'reciprocalFullUpperEnvelope',threshold)
  rows.append(rr);print(name,rows[-2]['points'],rows[-1]['points'],rows[-2]['newOrWorsened'],rr['newOrWorsened'],flush=True)
 for name,fn in bones.items():
  p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==atlas[p.stem]['sha256'];v=vtk.vtkSTLReader();v.SetFileName(str(p));v.Update();o=v.GetOutput();vv=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(vv[:,0]+14),1.7/S+vv[:,2]-1341,vv[:,1]+72+.08/S];MF=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
  r=rig.get(name);rot=Rotation.from_quat(r['q'])if r else Rotation.identity();bp=np.array(r['p'])/S if r else np.zeros(3);br=np.array(r['rest'])/S if r else np.zeros(3);posed=rot.apply(V-br)+bp
  check(name,V,MF,posed,.1,rot,bp,br)
 for x in sr['source']:
  name=x['id']
  if name=='v59TrapMiddle':continue
  def rd(d,r,t):b=(d/r['name']).read_bytes();assert H(b)==r['sha'];return np.frombuffer(b,t).reshape(-1,3)
  rest=rd(R/'reference',x['files']['rest'],'<f4').astype(float)/S;MF=rd(R/'reference',x['files']['faces'],'<u4');posed=rd(R,pose['files'][name],'<f4').astype(float)/S
  check(name,rest,MF,posed,.005,None,None,None)
 # Candidate upper has same exact full source topology for source and posed checks.
 UP=D/'upper-lip-h6-100-0930-part';ur=json.load(open(UP/'receipt.json'))
 def urd(k,t,h):b=(UP/f'trap-{k}.bin').read_bytes();assert H(b)==ur[h];return np.frombuffer(b,t).reshape(-1,3)
 us=urd('source-mm','<f8','sourceMmSHA');uf=urd('faces','<u4','facesSHA');up=urd('decoded','<f8','decodedSHA')/S
 check('upper-candidate',us,uf,up,.005,None,None,None)
q={'scope':__doc__,'mode':tag,'angle':angle,'baseDecodedSHA':load('middle-shoulder-h2-base1000')[-1]['decodedSHA'],'candidateDecodedSHA':r1['decodedSHA'],'changedVertices':int(changed.sum()),'affectedFaces':len(affected),'bonesExamined':82,'otherMusclesExamined':16,'separateUpperCandidateExamined':True,'rows':rows,'totals':{k:sum(x[k]for x in rows)for k in ['points','baseAdverse','candidateAdverse','newOrWorsened','uncertainBase','uncertainCandidate','newUncertain']},'releaseReady':False}
(Q/(tag+'-depth-audit1000'+(''if angle==135 else '-a'+str(angle))+'.json')).write_text(json.dumps(q,indent=2));print(q['totals'])
