"""Independent whole 82 source bone signed-depth original vertex/edge/
face-center sample audit for four research same-chart muscles. Preserve
original source depth reserve; stock neighbor raw guide is an estimate,
not a native rendered baseline. No release claim."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,re,sys,importlib.util,time
import vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial.transform import Rotation
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
t=load('t','research/20261231-1400/trap-grid-screen1400.py');nd=load('nd','research/20261231-1330/native-depth1330.py');g=t.g;D=t.D;S=t.S;H=t.H;ts=time.time();R=Path('/tmp/stock-component1000');P=D/'neighbor-raw1430'
tag=sys.argv[1];a=int(tag.split('-')[2]);Z=np.load(D/(tag+'.npz'));sr=json.load(open(R/'receipt.json'));p=next(x for x in sr['poses']if x['angle']==a);rig=p['meta']['bones'];sampleData=[];ids=[];rows=[];baseD=[];sizes=[]
def samples(k,X,F,base,basefield=None):
 E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sampling=lambda x:np.concatenate([x,x[E].mean(1),x[F].mean(1)]);X0=sampling(X);j,w=g.weights(X0,Z['lo'],Z['n'],float(Z['step']));Y=np.einsum('ij,ijk->ik',w,Z['field'][j])
 if basefield is not None:
  j,w=g.weights(X0,basefield['lo'],basefield['n'],float(basefield['step']));B=np.einsum('ij,ijk->ik',w,basefield['field'][j])
 else:B=sampling(base)
 sampleData.append(X0);baseD.append(B);rows.append(Y);ids.append(k);sizes.append(len(X0))
samples('v59TrapUpper',t.X,t.F,None,np.load(D/f'trap-sampled-{a}.npz'))
for k in ['v58RhomboidMajor','v58RhomboidMinor','v58Levator']:
 r=next(x for x in sr['source']if x['id']==k);f=r['files'];raw=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);par=np.fromfile(P/f'{k}-parent.bin','<u4')
 c=np.fromfile(R/'reference'/f['rest']['name'],'<f4').reshape(-1,3).astype(float)/S;v=np.fromfile(R/p['files'][k]['name'],'<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/'reference'/f['weights']['name'],'<f4');base=raw+v[par]-c[par];base[w[par]==0]=raw[w[par]==0];samples(k,raw,F,base)
X0=np.concatenate(sampleData);Y={'priorGuide':np.concatenate(baseD),'common':np.concatenate(rows)};N=len(X0);start=np.r_[0,np.cumsum(sizes)]
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={r['id']:r for r in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
def mesh(fn):
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idx[fn[:-4]]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();b=rd.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];f=vtk_to_numpy(b.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(b);return v,f
def depth(m,p,lo,hi):
 ids=np.flatnonzero(np.all((p>=lo)&(p<=hi),axis=1));d=np.zeros(N);u=np.zeros(N,bool)
 if len(ids):
  ds,fs,bc,flag,w=m.query(p[ids],threads=2);d[ids]=np.maximum(-ds,0);u[ids]=(flag!=0)&(np.abs(ds)>1e-6)
 return d,u
out=[];summary={k:{m:{'bad':0,'unresolved':0,'newVsGuide':0,'worseVsGuide':0,'maxExtraMm':0.}for m in Y}for k in ids}
for bone,fn in bones.items():
 V,F=mesh(fn);lo=V.min(0);hi=V.max(0);rot=Rotation.from_quat(rig[bone]['q'])if bone in rig else Rotation.identity();p=np.array(rig[bone]['p'])/S if bone in rig else np.zeros(3);rest=np.array(rig[bone]['rest'])/S if bone in rig else np.zeros(3);posed={k:rot.inv().apply(y-p)+rest for k,y in Y.items()}
 if not any(np.any(np.all((q>=lo)&(q<=hi),axis=1))for q in posed.values()):continue
 with nd.Mesh(V,F)as m:
  d0,u0=depth(m,X0,lo,hi);prev=None
  for mode,v in posed.items():
   d,u=depth(m,v,lo,hi);delta=d-d0
   for k,s,e in zip(ids,start[:-1],start[1:]):
    z=delta[s:e];bad=z>.1;p0=prev[s:e]if prev is not None else z;rec={'bone':bone,'muscle':k,'mode':mode,'bad':int(bad.sum()),'unresolved':int((u[s:e]|u0[s:e]).sum()),'newVsGuide':int((bad&(p0<=.1)).sum()),'worseVsGuide':int((z>np.maximum(p0,.1)+1e-6).sum()),'maxExtraMm':float(z.max(initial=0))};out.append(rec);q=summary[k][mode]
    for field in ['bad','unresolved','newVsGuide','worseVsGuide']:q[field]+=rec[field]
    q['maxExtraMm']=max(q['maxExtraMm'],rec['maxExtraMm'])
   if prev is None:prev=delta
 print(bone,[(k,summary[k]['common']['bad'])for k in ids],flush=True)
(D/(tag+'-bone1430.json')).write_text(json.dumps({'scope':__doc__,'angle':a,'samples':dict(zip(ids,map(int,sizes))),'fieldSHA':H(Z['field'].tobytes()),'rows':out,'summary':summary,'seconds':time.time()-ts,'releaseReady':False},indent=2));print(summary,flush=True)
