"""Posterior deltoid: all-component independent conforming tetrahedra for the verified
rest-safe reduced source, plus unmodified pinned STL as a separate source reference.
Core2 virtual fascia masks are prior research hypotheses, not measured attachment.
Preserve every source vertex and all disconnected components; no silent deletion."""
from pathlib import Path as P
import numpy as np,json,hashlib,io,subprocess,time,vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu
R=P('research');OUT=P('test-results/v077-post-all-tetra-0830');OUT.mkdir(parents=True,exist_ok=True);s=.00555
H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(R/'v077-20261229-0530-restsafe-topology-manifest.json'));parts=[]
for x in m['parts']:
 b=(R/x['name']).read_bytes();assert H(b)==x['sha256'];parts.append(b)
b=b''.join(parts);assert H(b)==m['sha256']=='68b4b218f09ed0886c52d231f3803c37c58ff47be0085facf5bf37b3088f798c';z=np.load(io.BytesIO(b));V=z['positionsMm'];F=z['faces'].astype(int);rawidx=z['rawIndices'];cluster=z['clusterIndices'];assert (len(V),len(F))==(13145,26250)
p=R/'v077-20261229-0700-raw-core2-weights.f32';raw=p.read_bytes();assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()=='9d808a3c4fdbfea3eeea9d71f92b1c767b99c274';w=np.frombuffer(raw,'<f4');assert len(w)==len(V) and (w==0).sum()==338 and (w==1).sum()==561
# Independently read the original STL identified in the app. Exact raw topology, NOT repaired source.
p=P('/tmp/post0830/FMA34684.stl');raw=p.read_bytes();assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()=='c83b8831ee7355be09be6b7f4be8a12ac3c54090';r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();a=vtk_to_numpy(r.GetOutput().GetPoints().GetData()).astype(float);Vr=np.c_[-(a[:,0]+14),1.70/s+a[:,2]-1341,a[:,1]+72+.08/s];Fr=vtk_to_numpy(r.GetOutput().GetPolys().GetData()).reshape(-1,4)[:,1:].astype(int)
dd,nn=cKDTree(Vr).query(V);print('SOURCE',len(Vr),len(Fr),'reduced',len(V),len(F),'nearestOriginalMaxMm',float(dd.max()),'exactRawIndexOrder',bool(len(rawidx)==len(nn) and np.array_equal(rawidx,nn)),flush=True)
assert dd.max()<.0001, 'reduced vertices are not original source coordinates';assert len(np.unique(nn))==len(V)
# Source setup, independently reconstruct fixed pins from rigid skeleton e0/101, compare archived exact102-like candidate at 101.
root=P('/tmp/post0830/p53');root=next(p.parent for p in root.rglob('receipt.json'));q=json.load(open(root/'receipt.json'))
def pose(e):
 fr=next(x for x in q['source']if x['elev']==e);p=fr['meta']['bones'];rows=[]
 for k in ['scapula','humerus']:
  x=p[k];rot=Rotation.from_quat(x['q']);rest=np.array(x['rest'])/s;pos=np.array(x['p'])/s;rows.append(rot.apply(V-rest)+pos)
 return (1-w[:,None])*rows[0]+w[:,None]*rows[1]
Y0=pose(0);Y101=pose(101);arch=(R/'v077-20261229-0700-raw-core2.f32').read_bytes();assert hashlib.sha1(f'blob {len(arch)}\0'.encode()+arch).hexdigest()=='fd9c2de03e843b8a3e780e391d883729238eebac';old=np.frombuffer(arch,'<f4').reshape(-1,3).astype(float)/s
pin=(w==0)|(w==1);err=np.linalg.norm(Y101[pin]-old[pin],axis=1);print('RIGID_ANCHOR_MATCH',int(pin.sum()),float(err.max()),float(np.sqrt(np.mean(err*err))),flush=True);assert err.max()<.0001
np.savez_compressed(OUT/'restsafe-source.npz',positionsMm=V,faces=F,rawIndices=rawidx,clusterIndices=cluster,origin=w==0,insertion=w==1,weights=w,sourceNearestRaw=nn)
np.savez_compressed(OUT/'original-source.npz',positionsMm=Vr,faces=Fr)
y=(Y0*s).astype('<f4');y.tofile(OUT/'posterior-core2-linear-0.f32')
def components(V,F):
 es=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);e,c=np.unique(es,axis=0,return_counts=True);assert np.all(c==2),('nonmanifold boundary',int((c!=2).sum()))
 graph=coo_matrix((np.ones(2*len(e)),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),shape=(len(V),len(V))).tocsr()
 n,labels=connected_components(graph,directed=False)
 return [np.flatnonzero(labels==k)for k in range(n)],labels
def surfacevol(V,F):
 A=V[F];c=V.mean(0);u=A-c;return float(np.einsum('ij,ij->i',u[:,0],np.cross(u[:,1],u[:,2])).sum()/6)
def parse(p,n,typ):
 ls=[x.split('#')[0].split()for x in p.read_text().splitlines()if x.split('#')[0].split()];k=int(ls[0][0]);return np.array([[typ(v)for v in x[:n+1]]for x in ls[1:1+k]])
def one(v,f,flags,temp):
 temp.mkdir(exist_ok=True,parents=True)
 if len(v)==4 and len(f)==4:
  assert {tuple(x)for x in np.sort(f,axis=1)}=={(0,1,2),(0,1,3),(0,2,3),(1,2,3)}
  return v.copy(),np.array([[0,1,2,3]],int),f.copy(),'exact simplex'
 p=temp/'mesh.poly'
 with p.open('w')as q:
  print(len(v),3,0,0,file=q)
  for i,x in enumerate(v):print(i+1,*[format(k,'.17g')for k in x],file=q)
  print(len(f),0,file=q)
  for x in f:print('1 0',file=q);print('3',*(x+1),file=q)
  print(0,file=q);print(0,file=q)
 result=subprocess.run(['tetgen',flags,p.name],cwd=temp,capture_output=True,text=True,timeout=150)
 if result.returncode:raise RuntimeError(result.stdout[-1000:]+' '+result.stderr[-1000:])
 n=parse(temp/'mesh.1.node',3,float);e=parse(temp/'mesh.1.ele',4,int);b=parse(temp/'mesh.1.face',3,int);ids=n[:,0].astype(int);index={k:i for i,k in enumerate(ids.tolist())};W=n[:,1:];T=np.vectorize(index.__getitem__)(e[:,1:]);BF=np.vectorize(index.__getitem__)(b[:,1:]);return W,T,BF,'TetGen'
def jd(X,T):return np.linalg.det(np.stack([X[T[:,i]]-X[T[:,0]]for i in [1,2,3]],axis=2))
reports=[]
for name,v,f in [('restsafe',V,F),('original',Vr,Fr)]:
 comps,lab=components(v,f);print('COMPONENTS',name,[(len(c),int((lab[f[:,0]]==k).sum()))for k,c in enumerate(comps)],flush=True)
 for variant,flags in [('boundary','-pYQ'),('volume20','-pYa20Q')]:
  t=time.monotonic();parts=[];Wlist=[];Tlist=[];blist=[];ilist=[];ofs=0;partsMeta=[];surfaceOnly=[];surfaceOnlyFaces=[]
  for k,idx in enumerate(comps):
   sel=lab[f[:,0]]==k;F0=f[sel];assert np.all(lab[F0]==k)
   mp=np.full(len(v),-1,int);mp[idx]=np.arange(len(idx));vv=v[idx];ff=mp[F0];sv=surfacevol(vv,ff)
   try:
    W,T,BF,method=one(vv,ff,flags,P('/tmp/post0830/tet')/f'{name}-{variant}-{k}')
    Bi=np.unique(BF);ds,ix=cKDTree(vv).query(W[Bi]);assert ds.max()<1e-8 and len(Bi)==len(vv) and len(np.unique(ix))==len(vv)
    bmap=np.full(len(W),-1,int);bmap[Bi]=ix;surface=np.sort(bmap[BF],axis=1);assert {tuple(a)for a in surface}=={tuple(a)for a in np.sort(ff,axis=1)}
    j=jd(W,T);assert abs(j).min()>0;vol=abs(j).sum()/6;assert abs(vol/abs(sv)-1)<1e-8
    Wlist.append(W);Tlist.append(T+ofs);blist.append(Bi+ofs);ilist.append(idx[ix]);ofs+=len(W)
    pm={'component':k,'sourceVertices':len(idx),'sourceFaces':len(ff),'tetNodes':len(W),'tetra':len(T),'interior':len(W)-len(Bi),'boundaryExact':True,'signedSurfaceVolumeMm3':sv,'volumeRatio':vol/abs(sv),'method':method}
   except Exception as exc:
    # Retain these surfaces in outputs. Do NOT represent zero/net-zero or invalid
    # source components as volumetric material. Distinguish planar sheet and
    # duplicate reverse faces, including all vertices and every original face.
    uf,uc=np.unique(np.sort(ff,axis=1),axis=0,return_counts=True)
    parity=np.array([(-1)**sum(int(t[i]>t[j])for i in range(3)for j in range(i+1,3))for t in ff])
    rev=True
    for face in uf:
     use=(np.sort(ff,axis=1)==face).all(1)
     rev=rev and int(use.sum())==2 and parity[use].sum()==0
    rank=int(np.linalg.matrix_rank(vv-vv.mean(0),tol=1e-8));vvf=vv[ff];ar=np.linalg.norm(np.cross(vvf[:,1]-vvf[:,0],vvf[:,2]-vvf[:,0]),axis=1)/2
    sourceOnly=bool(abs(sv)<1e-8 and (rank<=2 or rev))
    pm={'component':k,'sourceVertices':len(idx),'sourceFaces':len(ff),'error':str(exc),'signedSurfaceVolumeMm3':sv,'boundaryExact':False,'rank':rank,'reverseDuplicateSurface':bool(rev),'sourceFaceAreaMm2':float(ar.sum()),'verifiedSurfaceOnly':sourceOnly}
    surfaceOnly.extend(idx.tolist());surfaceOnlyFaces.extend(np.flatnonzero(sel).tolist())
   partsMeta.append(pm)
  row={'name':name,'variant':variant,'components':partsMeta,'allComponentsExact':all(p['boundaryExact']for p in partsMeta),'seconds':time.monotonic()-t}
  if Wlist:
   W=np.concatenate(Wlist);T=np.concatenate(Tlist);Bi=np.concatenate(blist);ix=np.concatenate(ilist);so=np.asarray(surfaceOnly,int);sf=np.asarray(surfaceOnlyFaces,int)
   assert len(Bi)+len(so)==len(v) and len(np.unique(np.r_[ix,so]))==len(v) and np.max(abs(W[Bi]-v[ix]))<1e-8
   np.savez_compressed(OUT/f'{name}-{variant}-tets.npz',nodesMm=W,elements=T,tetBoundaryIndices=Bi,sourceBoundaryIndices=ix,surfaceOnlyIndices=so,surfaceOnlyFaces=sf)
   row.update({'tetNodes':len(W),'tetra':len(T),'interior':len(W)-len(Bi),'boundaryFaces':len(f)-len(sf),'sourceVertices':len(v),'sourceFaces':len(f),'surfaceOnlyIndices':so.tolist(),'surfaceOnlyFaces':sf.tolist(),'positiveComponentsExact':all(p['boundaryExact'] or p.get('verifiedSurfaceOnly',False) for p in partsMeta),'minTetVolume':float(abs(jd(W,T)).min()/6)})
   if name=='restsafe':
    mp=np.full(len(W),-1,int);mp[Bi]=ix;mask=np.zeros(len(W),bool);mask[Bi]=pin[ix];Omask=np.zeros(len(W),bool);Omask[Bi]=w[ix]==0;Imask=np.zeros(len(W),bool);Imask[Bi]=w[ix]==1
    row['fixedOnlyTets']=int(mask[T].all(1).sum());row['mixedFixedTets']=int((mask[T].all(1)&Omask[T].any(1)&Imask[T].any(1)).sum())
  reports.append(row);print('TET_RESULT',json.dumps(row),flush=True)
  (OUT/'receipt.json').write_text(json.dumps({'scope':__doc__,'rigid101FixedMaxMm':float(err.max()),'proxyOrigin':int((w==0).sum()),'originalInsertion':int((w==1).sum()),'sourceNearestMaxMm':float(dd.max()),'rows':reports,'releaseReady':False},indent=2))
