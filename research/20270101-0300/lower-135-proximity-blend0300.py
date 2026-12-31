"""Separate research-only soft geometric source-scapula proximity
comparison. No new anatomical owner, no source-pin changes. Taper the
prior provisional chart difference near its actual source-adjacency
witnesses; screen material and source-relative scapula depths before
any exact full geometry test."""
from pathlib import Path
import json,numpy as np,hashlib,sys,importlib.util,vtk,time,itertools
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid0300');P=Path('../grid0200/lower-raw');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
seed='lower-scapula-gap-a0200';hyp='lower-hypothesis-contact-a135-h16-t0.01-w0-residual0200';z=np.load(D/(seed+'.npz'));u=np.load(D/(hyp+'.npz'));assert np.array_equal(z['lo'],u['lo'])and np.array_equal(z['n'],u['n'])and z['step']==u['step'];Y=z['field'];pin=z['pinTrunk'];assert np.array_equal(Y[pin],u['field'][pin])
k='v59TrapLower';Xr=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);X=np.c_[-(Xr[:,0]+14),1.7/S+Xr[:,2]-1341,Xr[:,1]+72+.08/S];F0=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);p=u['hypothesisPins'];assert len(p)==227
rig=json.load(open('/tmp/stock-midpoint0030/receipt.json'));rb=next(x['meta']['bones']['scapula']for x in rig['poses']if x['angle']==135);rot=Rotation.from_quat(rb['q']);br=np.array(rb['rest'])/S;bp=np.array(rb['p'])/S;want=rot.apply(X[p]-br)+bp
h=float(z['step']);n=z['n'];nodes=z['lo']+h*np.indices(tuple(n)).reshape(3,-1).T;dist=cKDTree(X[p]).query(nodes)[0];delta=u['field']-Y
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('g.metrics=')])
j,w=weights(X,z['lo'],z['n'],h);ia,ib=tetra_edges(n);T=z['referenceRotation'];base=np.einsum('ij,ijk->ik',w,Y[j])
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));a=next(x for x in atlas['verified']if x['id']=='FMA13395');f=Path('/tmp/atlas0530/FMA13395.stl');assert H(f.read_bytes())==a['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(f));reader.Update();o=reader.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];Fb=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(V,Fb)as M:
 ds,_,_,flags,_=M.query(X,threads=4);assert not (((flags!=0)&(abs(ds)>1e-6))).any();reserve=np.maximum(-ds,0)
 def score(A):
  p0=np.einsum('ij,ijk->ik',w,A[j]);d,_,_,fl,_=M.query(rot.inv().apply(p0-bp)+br,threads=4);extra=np.maximum(-d,0)-reserve;target=np.linalg.norm(p0[p]-want,axis=1);J0=J(A,ia,ib,h);q=met(J0);B=T.T@J0;mo=np.linalg.eigvalsh((B+B.transpose(0,2,1))*.5)[:,0];q.update(monoBad=int((mo<.012).sum()),monoMin=float(mo.min()),targetRMSMm=float(np.sqrt(np.mean(target**2))),targetMaxMm=float(target.max()),boneAdverse=int((extra>.1).sum()),boneExtraSum=float(np.maximum(extra,0).sum()),boneExtraMax=float(extra.max()),uncertain=int(((fl!=0)&(abs(d)>1e-6)).sum()),maxDeformationChangeMm=float(np.linalg.norm(p0-base,axis=1).max()));return q,extra
 baseQ,b0=score(Y);print('BASE',baseQ,flush=True);rows=[];rank=[]
 for radius in [24,40,64,100]:
  x=np.clip(1-dist/radius,0,1);x=x*x*(3-2*x);x[pin]=0
  for alpha in [.025,.06,.12,.24,.4]:
   A=Y+alpha*x[:,None]*delta;assert np.array_equal(A[pin],Y[pin]);q,e=score(A);q.update(radiusMm=radius,alpha=alpha,rawPointExtraWorsened=int((e>np.maximum(.1,b0)+1e-6).sum()));rows.append(q);print(radius,alpha,q['badTets'],q['monoBad'],q['targetRMSMm'],q['boneAdverse'],q['boneExtraMax'],q['rawPointExtraWorsened'],flush=True)
   if not(q['badTets']or q['monoBad']or q['uncertain']) and q['boneExtraSum']<baseQ['boneExtraSum'] and q['targetRMSMm']<baseQ['targetRMSMm']:rank.append((q['rawPointExtraWorsened'],q['boneExtraSum'],q['targetRMSMm'],A,q))
 rank.sort(key=lambda x:x[:3]);best=[]
 for i,(_,_,_,A,q)in enumerate(rank[:4]):
  name=f'lower-proximity-blend-rank{i}-0300';f=D/(name+'.npz');np.savez_compressed(f,lo=z['lo'],n=n,step=h,field=A,referenceRotation=T,pinTrunk=pin);v=dict(tag=name,rank=i,fileSHA=H(f.read_bytes()),fieldSHA=H(A.tobytes()),**q,releaseReady=False);best.append(v)
res=dict(scope=__doc__,baseline=seed,provisional=hyp,actualSourceAdjacencyPoints=len(p),baselineStats=baseQ,scan=rows,best=best,releaseReady=False,seconds=time.time()-ts);(G/'lower-proximity-blend-scan0300.json').write_text(json.dumps(res,indent=2));print('BEST',[(x['tag'],x['radiusMm'],x['alpha'],x['boneExtraMax'],x['rawPointExtraWorsened'])for x in best])
