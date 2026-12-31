"""Determine whether middle deltoid source points that are covered by
fully frozen prior-posterior support have unavoidable added bone depth.
Uses exact rational barycentric source support, measured bone pose,
and independent numerical signed depth. No geometry or attachment edits."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,gzip,sys,time,importlib.util,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid2100');P=D/'shared-midpost-canonical2100';R=Path('/tmp/stock-component1000');H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000)
tag=sys.argv[1];z=np.load(D/(tag+'.npz'));lo=tuple(Q(float(x))for x in z['lo']);n=tuple(map(int,z['n']));h=Q(float(z['step']));frozen=set(map(int,np.union1d(np.union1d(z['pinScapula'],z['pinHumerus']),z['posteriorFrozenNodes'])));part=D/'shared-midpost-canonical-partition-h6-p000';stem='shared-midpost-canonical-partition2100'
m=json.load(open(P/'manifest.json'));rg=next(x for x in m['ranges']if x['id']=='v60DeltMid');r=json.load(open(part/(stem+'.json')));a=np.load(part/(stem+'.npz'));X=np.fromfile(P/'rawAtlas.f64','<f8').reshape(-1,3);F=a['faces'];pa=a['parent'];sel=(pa>=rg['faceStart'])&(pa<rg['faceEnd']);ids=np.union1d(np.arange(rg['vertexStart'],rg['vertexEnd']),np.unique(F[sel]));assert H(X.tobytes())==r['sourceSHA']and H(F.tobytes())==r['facesSHA']
b=(part/(stem+'-exact.json.gz')).read_bytes();assert H(b)==r['exactCoordinatesGzipSHA'];raw=gzip.decompress(b);assert H(raw)==r['exactCoordinatesDecodedSHA'];new=json.loads(raw)
def mm(v):
 a,b,c=[Q(float(x))for x in v];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
ff=np.zeros(len(ids),bool);ts=time.time()
for o,i in enumerate(ids):
 p=mm(X[i])if i<len(X)else[Q(x)for x in new[i-len(X)]];u=[(p[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];q=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in q)
 order=sorted(range(3),key=lambda k:-q[k]);a0,b0,d0=[q[k]for k in order];w=[1-a0,a0-b0,b0-d0,d0];nodes=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]];stride=[n[1]*n[2],n[2],1]
 for k in order:nodes.append(nodes[-1]+stride[k])
 ff[o]=all(j in frozen for j,wt in zip(nodes,w)if wt>0)
A=D/(tag+'-parts');row=next(a for a in json.load(open(A/'receipt.json'))['rows']if a['id']=='v60DeltMid')
src=np.fromfile(A/'v60DeltMid-source-mm.bin','<f8').reshape(-1,3);Y=np.fromfile(A/'v60DeltMid-decoded.bin','<f8').reshape(-1,3)/float(S);assert len(src)==len(ids)==len(Y)and H(src.tobytes())==row['sourceMmSHA']
sr=json.load(open(R/'receipt.json'));rig=next(a['meta']['bones']for a in sr['poses']if a['angle']==135)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={r['id']:r for r in atlas['verified']};spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
rows=[];ww=[]
for bone,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl')]:
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idmap[fn[:-4]]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();a=rd.GetOutput();v=vtk_to_numpy(a.GetPoints().GetData()).astype(float);S0=float(S);V=np.c_[-(v[:,0]+14),1.7/S0+v[:,2]-1341,v[:,1]+72+.08/S0];F=np.asarray(vtk_to_numpy(a.GetPolys().GetData()).reshape(-1,4)[:,1:],'<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(a)
 q=rig[bone];rot=Rotation.from_quat(q['q']);p=np.array(q['p'])/S0;r0=np.array(q['rest'])/S0;Yb=rot.inv().apply(Y-p)+r0;M=nd.Mesh(V,F);ix=np.flatnonzero(((Yb>=V.min(0))&(Yb<=V.max(0))).all(1));d,_,_,fl,_=M.query(Yb[ix],threads=4);ds,_,_,fs,_=M.query(src[ix],threads=4);assert not np.any(((fl!=0)&(np.abs(d)>1e-6))|((fs!=0)&(np.abs(ds)>1e-6)));M.close();ex=np.maximum(-d,0)-np.maximum(-ds,0);bad=ex>.1;fix=ff[ix];row=dict(bone=bone,queries=len(ix),adverse=int(bad.sum()),fullyFrozenAdverse=int((bad&fix).sum()),maxAdverse=float(ex.max(initial=0)),frozenMaxAdverse=float(ex[fix].max(initial=0)));rows.append(row)
 for j in np.flatnonzero(bad&fix):ww.append(dict(bone=bone,sourceIndex=int(ids[ix[j]]),localIndex=int(ix[j]),sourceMm=src[ix[j]].tolist(),poseMm=Y[ix[j]].tolist(),excessMm=float(ex[j])))
out=dict(scope=__doc__,tag=tag,midCanonicalVertices=len(ids),fullyFrozenVertexCount=int(ff.sum()),rows=rows,witness=ww,seconds=time.time()-ts,releaseReady=False);(G/'mid-frozen-bone-witness2100.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k!='witness'})
