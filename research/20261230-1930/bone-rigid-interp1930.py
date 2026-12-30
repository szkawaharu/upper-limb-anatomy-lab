"""Numerical conservative depth enclosure over stored-linear LAT world
surface and a continuous rigid bone interpolant: quaternion shortest-arc
SLERP plus linear pivot translation. This is NOT equality to actual
nonlinear app rig path. Bone-local chord error bound is M/8 with M bound
on u'' for R(t)^T (X(t)-p(t))+rest:
omega^2 * max||X-p|| + 2*omega * ||X'-p'||.
Full triangle barycentric/time cells enclosed using signed-distance
1-Lipschitz on closed atlas meshes, original rest reference and existing
0.1 mm gate. No medical or physical-device claim."""
from pathlib import Path
import numpy as np,json,hashlib,sys,re
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
R=Path('research');D=Path('../../work1930interp');P=Path('/tmp/native-lat-field0200');S=.00555;s=S;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();AT=Path('/tmp/atlas0530')
mode=sys.argv[1];a=float(sys.argv[2]);z=float(sys.argv[3]);B=Path('../../work1730adaptexact/expanded-source');part=np.load(B/'compact-common-partition1200.npz');F=part['faces'].astype(int);parents=part['parent'];base=np.load(B/f'conforming-common-{mode}1200-diagnostic.npz');X=base['source64'][part['used']];rest=X[F]
def path(x):
 return {0.8125:Path('../../work1830vertex/tent-pose-0.8125'),.828125:Path('../../work1930mid/prism-pose-0.828125'),.84375:Path('../../work1900higher/tent-pose-0.84375')}[x]
def load(x):
 p=path(x);b=(p/f'{mode}-decoded.bin').read_bytes();r=json.load(open(p/f'{mode}-split.json'));assert H(b)==r['decodedSHA'] and H(F.astype('<u4').tobytes())==r['facesSHA'];v=np.frombuffer(b,'<f8').reshape(-1,3)/S;return v[F],r['decodedSHA']
V0,h0=load(a);V1,h1=load(z);changed=np.arange(len(F))
atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids0={r['id']:r for r in atlas['verified']};assert atlas['allPassed']
bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'))
bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones.update({r['id']:r['file']for r in man});assert len(bones)==82
rig=json.load(open('../../work1830/rig-refine-bones1830.json'));r0=rig[f'{a:g}'];r1=rig[f'{z:g}'];identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
def sd(b,pts):
 if not len(pts):return np.empty(0)
 u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(pts));b.d.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(pts),deep=False),u);return vtk_to_numpy(u).copy()
def split(t,edge):
 i=np.arange(len(t));j=edge;k=(edge+1)%3;l=(edge+2)%3;a=t[i,j];b=t[i,k];c=t[i,l];m=(a+b)*.5;return np.stack([np.stack([a,m,c],1),np.stack([m,b,c],1)],1).reshape(-1,3,3)
def audit(b,T,U,V,I,E):
 bad=set();unc=set();cells=0;maxObs=0.;maxBound=0.;tol=.1;reserve=.00001
 for depth in range(40):
  if not len(I):break
  cells+=len(I)
  if cells>10000000:unc.update(I.tolist());break
  disp=np.maximum(N(U-T).max(1),N(V-T).max(1))+E+reserve;easy=disp<=tol;maxBound=max(maxBound,float(disp[easy].max(initial=0)))
  T,U,V,I,E,disp=T[~easy],U[~easy],V[~easy],I[~easy],E[~easy],disp[~easy]
  if not len(I):break
  c=T.mean(1);d=(U.mean(1)+V.mean(1))*.5;rt=N(T-c[:,None]).max(1);ru=np.maximum(N(U-d[:,None]).max(1),N(V-d[:,None]).max(1))+E
  d1=sd(b,d);d0=sd(b,c);obs=np.maximum(-d1,0)-np.maximum(-d0,0);mx=np.minimum(np.maximum(-d1+ru+reserve,0)-np.maximum(-d0-rt-reserve,0),disp)
  maxObs=max(maxObs,float(obs.max(initial=0)));good=mx<=tol;maxBound=max(maxBound,float(mx[good].max(initial=0)));fail=obs>tol+reserve+E;bad.update(I[fail].tolist());keep=~(good|fail)&~np.isin(I,list(bad))
  if not keep.any():break
  if depth==39:unc.update(I[keep].tolist());break
  T,U,V,I,E=T[keep],U[keep],V[keep],I[keep],E[keep]
  # Choose time subdivision when inter-endpoint motion is larger
  # than the maximum spatial edge, otherwise bisect longest paired edge.
  tlen=N(V-U).max(1);edges=N(T[:,[1,2,0]]-T)+N(U[:,[1,2,0]]-U)+N(V[:,[1,2,0]]-V)
  tm=tlen>edges.max(1)/3;sm=~tm;e=np.argmax(edges[sm],1);M=(U[tm]+V[tm])*.5
  Ts=np.concatenate([split(T[sm],e),T[tm],T[tm]],axis=0)
  Us=np.concatenate([split(U[sm],e),U[tm],M],axis=0);Vs=np.concatenate([split(V[sm],e),M,V[tm]],axis=0)
  Is=np.concatenate([np.repeat(I[sm],2),I[tm],I[tm]]);Es=np.concatenate([np.repeat(E[sm],2),E[tm],E[tm]])
  T,U,V,I,E=Ts,Us,Vs,Is,Es
 return {'violating':len(bad),'unresolved':len(unc-bad),'violationIDs':sorted(bad),'unresolvedIDs':sorted(unc-bad),'cells':cells,'maxObservedChordExtraMm':maxObs,'maxCertifiedUpperMm':maxBound}
res={'scope':__doc__,'mode':mode,'interval':[a,z],'candidateSHA':[h0,h1],'sourceParentCoverage':int(np.unique(parents).size),'rows':[],'releaseReady':False};out=D/f'bone-rigid-{mode}-{a:g}-{z:g}.json'
for name,fn in bones.items():
 data=(AT/fn).read_bytes();rr=ids0[fn[:-4]];assert H(data)==rr['sha256'] and hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==rr['gitBlobSha1']
 num=int(np.frombuffer(data,'<u4',count=1,offset=80)[0]);dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')]);v=np.frombuffer(data,dt,count=num,offset=84)['v'].reshape(-1,3).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];lo=v.min(0);hi=v.max(0)
 rr0=r0.get(name,identity);rr1=r1.get(name,identity);rot0=Rotation.from_quat(rr0['q']);rot1=Rotation.from_quat(rr1['q']);p0=np.asarray(rr0['p'])/S;p1=np.asarray(rr1['p'])/S;t0=np.asarray(rr0['rest'])/S;t1=np.asarray(rr1['rest'])/S;assert np.array_equal(t0,t1)
 om=float((rot0.inv()*rot1).magnitude())+1e-12
 W0=V0-p0;W1=V1-p1;U=rot0.inv().apply(W0.reshape(-1,3)).reshape(-1,3,3)+t0;V=rot1.inv().apply(W1.reshape(-1,3)).reshape(-1,3,3)+t0
 E=(om*om*np.maximum(N(W0).max(1),N(W1).max(1))+2*om*N(W1-W0).max(1))/8+1e-9
 l=np.minimum(U.min(1),V.min(1))-E[:,None];h=np.maximum(U.max(1),V.max(1))+E[:,None];mask=((l<=hi)&(lo<=h)).all(1);row={'bone':name,'sourceSHA':H(data),'sweptOverlap':int(mask.sum()),'slerpAngleRadUpper':om,'chordErrorUpperMm':float(E[mask].max(initial=0))}
 if mask.any():
  b=Bone(fn,identity);assert np.array_equal(lo,b.lo)and np.array_equal(hi,b.hi);ed=vtk.vtkFeatureEdges();ed.SetInputData(b.poly);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();closed=ed.GetOutput().GetNumberOfCells()==0;row['closedManifold']=closed
  if closed:row['restRelative']=audit(b,rest[mask],U[mask],V[mask],changed[mask],E[mask])
  else:row['restRelative']={'violating':0,'unresolved':int(mask.sum()),'cells':0}
  print(name,row['sweptOverlap'],row['chordErrorUpperMm'],row['restRelative']['violating'],row['restRelative']['unresolved'],flush=True)
 else:row['restRelative']={'violating':0,'unresolved':0,'cells':0}
 res['rows'].append(row);out.write_text(json.dumps(res,indent=2))
res['summary']={k:sum(r['restRelative'][k]for r in res['rows'])for k in ['violating','unresolved','cells']};out.write_text(json.dumps(res,indent=2));print('COMPLETE',res['summary'],len(res['rows']),flush=True)
