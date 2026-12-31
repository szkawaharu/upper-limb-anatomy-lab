"""Reconstruct precisely failed humerus reciprocal witnesses and newly
contacting anterior-deltoid parent regions, then lock their fine-node
supports for a separate retry. Temporary computational guards only."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid0400');S=.00555;base='deltoid-humerus-localh3-base-b0400';tag=sys.argv[1];A=D/(base+'-parts');B=D/(tag+'-parts');O=G/(tag+'-audit0530');z=np.load(G/(base+'.npz'));H=lambda b:hashlib.sha256(b).hexdigest()
src=np.fromfile(A/'v60DeltMid-source-mm.bin','<f8').reshape(-1,3);F=np.fromfile(A/'v60DeltMid-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(A/'v60DeltMid-parents.bin','<u4')
v0=np.fromfile(A/'v60DeltMid-decoded.bin','<f8').reshape(-1,3)/S;v1=np.fromfile(B/'v60DeltMid-decoded.bin','<f8').reshape(-1,3)/S
q=json.load(open(O/'exact.json'));parent=set(p[0]for row in q['rows']for p in row['addedExamples']);assert sum(x['added']for x in q['rows'])==sum(len(x['addedExamples'])for x in q['rows']);print('contact affected parents',sorted(parent))
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
V=np.fromfile(A/'v60DeltMid-source-original.bin','<f8').reshape(-1,3);V=np.c_[-(V[:,0]+14),1.7/S+V[:,2]-1341,V[:,1]+72+.08/S];K=np.fromfile(A/'v60DeltMid-source-faces.bin','<u4').reshape(-1,3)
p=Path('/tmp/atlas0530/FMA23130.stl');atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));assert H(p.read_bytes())==next(x['sha256']for x in atlas['verified']if x['id']==p.stem)
rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();o=rd.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);X=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];C=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4')
rig=json.load(open('/tmp/stock-broad0300/receipt.json'));r=next(x['meta']['bones']['humerus']for x in rig['poses']if x['angle']==135);Z=Rotation.from_quat(r['q']).apply(X-np.array(r['rest'])/S)+np.array(r['p'])/S
lo=np.minimum(v0.min(0),v1.min(0))-1;hi=np.maximum(v0.max(0),v1.max(0))+1;I=np.flatnonzero(((Z[C].min(1)<=hi)&(Z[C].max(1)>=lo)).all(1));FF=C[I];J=np.unique(FF);E=np.unique(np.sort(FF[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
samples=lambda v:np.vstack([v[J],v[E].mean(1),v[FF].mean(1)])
a=samples(X);b=samples(Z);sel=((b>=lo)&(b<=hi)).all(1);a=a[sel];b=b[sel]
with nd.Mesh(V,K)as M:ds,_,_,fls,_=M.query(a,threads=4)
with nd.Mesh(v0,F)as M:d0,i0,c0,fl0,_=M.query(b,threads=4)
with nd.Mesh(v1,F)as M:d1,i1,c1,fl1,_=M.query(b,threads=4)
x=np.maximum(-d0,0)-np.maximum(-ds,0);y=np.maximum(-d1,0)-np.maximum(-ds,0);bad=np.flatnonzero(y>np.maximum(x,.1)+1e-6);w=[]
for i in bad:
 parent.update([int(pa[i0[i]]),int(pa[i1[i]])]);w.append(dict(queryMm=b[i].tolist(),sourceMm=a[i].tolist(),before=float(x[i]),after=float(y[i]),face0=int(i0[i]),face1=int(i1[i]),parent0=int(pa[i0[i]]),parent1=int(pa[i1[i]]),bary0=c0[i].tolist(),bary1=c1[i].tolist()))
print('hum reciprocal failed',len(w),w)
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
v=src[np.unique(F[np.isin(pa,list(parent))])];lo=z['lo'];hi=lo+3*(z['n']-1);v=v[((v>=lo-1e-10)&(v<=hi+1e-10)).all(1)]
j,bw=weights(np.clip(v,lo,hi),lo,z['n'],3);locks=np.intersect1d(np.unique(j[bw>1e-12]),z['free'])
q=dict(scope=__doc__,base=base,rejected=tag,failedParents=sorted(parent),reciprocalBoneWitnesses=w,temporaryLocks=locks.tolist(),lockCount=len(locks),releaseReady=False);(G/(tag+'-feedback0530.json')).write_text(json.dumps(q,indent=2));print('locks',len(locks))
