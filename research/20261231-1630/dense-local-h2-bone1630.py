"""Denser all-82-bone signed-depth audit on actual decoded conforming
source surface. Each child vertex, unique edge midpoint, and child-face
centroid; source reserve computed at exactly corresponding source point.
Original sparse source-sample pass is not a complete surface proof."""
from pathlib import Path
import numpy as np,json,sys,hashlib,time,importlib.util,re
import vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid1600');R=Path('/tmp/stock-component1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
nd=load('nd','research/20261231-1330/native-depth1330.py')
seed='middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600';name='middle-last-local-h2-1600-surface1630';P=D/(name+'-part');A=D/'middle-last-local-h2-1600-patchguard1630-part';r=json.load(open(P/'receipt.json'));q=json.load(open(A/'receipt.json'))
def read(P,file,typ,sha):
 b=(P/file).read_bytes();assert H(b)==sha;return np.frombuffer(b,typ).reshape(-1,3)
X=read(P,'middle-source-mm.bin','<f8',r['sourceMmSHA']);F=read(P,'middle-faces.bin','<u4',r['facesSHA']);assert q['sourceMmSHA']==r['sourceMmSHA'] and q['facesSHA']==r['facesSHA'];YH2=read(P,'middle-decoded.bin','<f8',r['decodedSHA'])/S;YGuard=read(A,'middle-decoded.bin','<f8',q['decodedSHA'])/S
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda x:np.concatenate([x,x[E].mean(1),x[F].mean(1)]);X0=sample(X);N=len(X0);assert len(X)==len(YH2)==len(YGuard)
z=np.load(D/(seed+'.npz'));s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);j,w=weights(X0,z['lo'],z['n'],4.);H4=np.einsum('ij,ijk->ik',w,z['field'][j]);del j,w
Y={'H4':H4,'H2':sample(YH2),'patchguard-H2':sample(YGuard)}
sr=json.load(open(R/'receipt.json'));rig=next(x['meta']['bones']for x in sr['poses']if x['angle']==105)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={r['id']:r for r in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
def mesh(fn):
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idx[fn[:-4]]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();b=rd.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];f=vtk_to_numpy(b.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(b);return v,f
def depth(m,p,lo,hi):
 ids=np.flatnonzero(np.all((p>=lo)&(p<=hi),axis=1));d=np.zeros(N);u=np.zeros(N,bool)
 if len(ids):
  for start in range(0,len(ids),100000):
   a=ids[start:start+100000];ds,fs,bc,flag,w=m.query(p[a],threads=4);d[a]=np.maximum(-ds,0);u[a]=(flag!=0)&(np.abs(ds)>1e-6)
 return d,u
out=[];summary={k:{'bad':0,'unresolved':0,'newVsH4':0,'worseVsH4':0,'maxExtraMm':0.}for k in Y};checked=0;wit=[]
for bone,fn in bones.items():
 V,Fb=mesh(fn);lo=V.min(0);hi=V.max(0);rot=Rotation.from_quat(rig[bone]['q'])if bone in rig else Rotation.identity();p=np.array(rig[bone]['p'])/S if bone in rig else np.zeros(3);rest=np.array(rig[bone]['rest'])/S if bone in rig else np.zeros(3);posed={k:rot.inv().apply(y-p)+rest for k,y in Y.items()};checked+=1
 if not any(np.any(np.all((q>=lo)&(q<=hi),axis=1))for q in posed.values()):continue
 with nd.Mesh(V,Fb)as m:
  d0,u0=depth(m,X0,lo,hi);base=None
  for mode,y in posed.items():
   d,u=depth(m,y,lo,hi);delta=d-d0;bad=delta>.1
   if base is None:base=delta
   new=bad&(base<=.1);worse=delta>np.maximum(base,.1)+1e-6
   rec=dict(bone=bone,mode=mode,bad=int(bad.sum()),unresolved=int((u|u0).sum()),newVsH4=int(new.sum()),worseVsH4=int(worse.sum()),maxExtraMm=float(delta.max(initial=0)))
   out.append(rec);v=summary[mode]
   for k in ['bad','unresolved','newVsH4','worseVsH4']:v[k]+=rec[k]
   v['maxExtraMm']=max(v['maxExtraMm'],rec['maxExtraMm'])
   if bad.any():
    ids=np.flatnonzero(bad);top=ids[np.argsort(-delta[ids])[:20]]
    for i in top:wit.append(dict(bone=bone,mode=mode,index=int(i),sourceMm=X0[i].tolist(),sourceReserveMm=float(d0[i]),posedDepthMm=float(d[i]),additionalMm=float(delta[i]),identity='vertex'if i<len(X)else 'edge midpoint'if i<len(X)+len(E)else 'child centroid'))
    np.savez_compressed(G/('dense-h2-'+bone+'-'+mode+'.npz'),adverse=ids.astype('<u4'),extraMm=delta[ids],sourceMm=X0[ids])
 print(bone,[v for v in out if v['bone']==bone],flush=True)
assert checked==82
rec=dict(scope=__doc__,angle=105,vertices=len(X),edgeMidpoints=len(E),childCentroids=len(F),samples=N,checkedBones=checked,summary=summary,rows=out,topWitnesses=wit,seconds=time.time()-ts,releaseReady=False);(G/'dense-local-h2-bone1630.json').write_text(json.dumps(rec,indent=2));print(summary,flush=True)
