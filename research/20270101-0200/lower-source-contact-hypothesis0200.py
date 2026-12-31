"""Separate geometric-contact boundary hypothesis, never accepted as a
segmented insertion or a new anatomical owner. Existing exact trunk
pins immutable; only source points on actual source scapula are tested
as hypothetical rigid constraints at the measured 135-degree rig."""
from pathlib import Path
import sys,json,numpy as np,hashlib,importlib.util,vtk,time,itertools
from vtk.util.numpy_support import vtk_to_numpy
from scipy.sparse import coo_matrix,diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid0200');P=G/'lower-raw';R=G/'lower-raw-rig';k='v59TrapLower';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time();h=float(sys.argv[1]);angle=135.
raw=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);parent=np.fromfile(P/(k+'-parent.bin'),'<u4');sr=json.load(open(R/'receipt.json'))
w0=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');w=w0[parent].astype(float);C=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;trunk=np.flatnonzero(w==0);virt=C[w0==0];assert len(trunk)==2055
a=next(x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']if x['id']=='FMA13395');f=Path('/tmp/atlas0530/FMA13395.stl');assert H(f.read_bytes())==a['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(f));reader.Update();o=reader.GetOutput();V=vtk_to_numpy(o.GetPoints().GetData()).astype(float);FB=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(V,FB)as M:d,fi,bc,flag,_=M.query(raw,threads=4)
assert not flag.any();X=np.c_[-(raw[:,0]+14),1.7/S+raw[:,2]-1341,raw[:,1]+72+.08/S]
edges=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
t=next(x for x in next(p for p in sr['rawReplay']['rows']if p['angle']==angle)['modes']if x['mode']=='smooth');b=(R/t['positions']['name']).read_bytes();assert H(b)==t['positions']['sha'];Yt=np.frombuffer(b,'<f8').reshape(-1,3)/S
ss=Path('research/20261231-1000/component-grid1000.py').read_text();exec(ss[ss.index('def weights('):ss.index('def locks(')]);exec(ss[ss.index('def tetra_edges('):ss.index('def metrics(')])
ss=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(ss[ss.index('def met('):ss.index('g.metrics=')])
lo=np.floor(X.min(0)/h)*h-h;hi=np.ceil(X.max(0)/h)*h+h;n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node)
j,ww=weights(X,lo,n,h);jj,wv=weights(virt,lo,n,h);fixed0=np.unique(np.r_[j[trunk][ww[trunk]>0],jj[wv>0]]);ia,ib=tetra_edges(n);K=graph(ia,ib,N);K2=K@K/np.mean(K.diagonal())
rig=next(x['meta']['bones']for x in sr['poses']if x['angle']==angle)['scapula'];rot=Rotation.from_quat(rig['q']);T=Rotation.from_rotvec(rot.as_rotvec()*.5).as_matrix();transform=lambda a:rot.apply(a-np.array(rig['rest'])/S)+np.array(rig['p'])/S
area=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)/2;mass=np.bincount(F.ravel(),weights=np.repeat(area/3,3),minlength=len(X));mass=np.maximum(mass,np.median(mass[mass>0])*.05);mass/=mass.mean()
W=coo_matrix((ww.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(X),N)).tocsr();L=W.T@diags(mass)@W;rhs=W.T@(mass[:,None]*(Yt-X))
def evalJ(A):
 q=met(A);B=T.T@A;v=np.linalg.eigvalsh((B+B.transpose(0,2,1))*.5)[:,0];q.update(monoMin=float(v.min()),monoBad=int((v<.012).sum()));return q
def report(Y):
 q=evalJ(J(Y,ia,ib,h));mapped=W@Y;res=mapped-Yt;q['fitRMSMm']=float(np.sqrt(np.sum(mass[:,None]*res*res)/mass.sum()));q['contactHypothesisRmsResidualMm']=float(np.sqrt(np.mean(np.sum((mapped[hyp]-transform(X[hyp]))**2,1))));q['contactHypothesisMaxResidualMm']=float(np.linalg.norm(mapped[hyp]-transform(X[hyp]),axis=1).max());return q
out=[]
for thr in [.01,.05,.1,.25,.5,1.0]:
 hyp=np.flatnonzero(abs(d)<=thr);mask=np.zeros(len(raw),bool);mask[hyp]=True;ee=edges[mask[edges].all(1)];e=np.searchsorted(hyp,ee);mat=coo_matrix((np.ones(len(e)),(e[:,0],e[:,1])),shape=(len(hyp),len(hyp)));nc,labels=connected_components(mat,directed=False);sizes=np.bincount(labels);order=np.argsort(-sizes)
 comp=[dict(points=int(sizes[z]),bboxAtlas=[raw[hyp[labels==z]].min(0).tolist(),raw[hyp[labels==z]].max(0).tolist()])for z in order[:6]]
 fixed1=np.unique(j[hyp][ww[hyp]>0]);overlap=np.intersect1d(fixed0,fixed1);r=dict(thresholdMm=thr,points=len(hyp),components=int(nc),componentLargest=comp,sourceContactHypothesisSHA=H(hyp.astype('<u4').tobytes()),trunkSupportNodes=len(fixed0),hypotheticalScapulaSupportNodes=len(fixed1),conflicts=len(overlap),rows=[],releaseReady=False)
 if not len(overlap):
  fix=np.union1d(fixed0,fixed1);free=np.setdiff1d(np.arange(N),fix);Y0=node.copy();Y0[fixed1]=transform(node[fixed1]);d0=Y0-node
  for eta,lam in [(0.,0.),(1.,.25),(4.,.25),(16.,.25),(4.,1.),(16.,1.)]:
   A=K+eta*K2+lam*L+diags(np.full(N,1e-7));fac=splu(A[free][:,free].tocsc());dd=d0.copy();dd[free]=fac.solve(lam*rhs[free]-A[free][:,fix]@d0[fix]);Y=node+dd;assert np.array_equal(Y[fixed0],node[fixed0]);Y[fixed1]=Y0[fixed1];q=report(Y);q.update(eta=eta,lam=lam);r['rows'].append(q)
   print(h,thr,eta,lam,q['badTets'],q['monoBad'],q['fitRMSMm'],q['contactHypothesisMaxResidualMm'],flush=True)
  # save best bad-count fit only if all material criteria actually pass.
  r['passingRows']=int(sum((q['badTets']==q['monoBad']==0 and q['minSingular']>=.50005 and q['maxSingular']<=1.99995 and q['minDet']>=.50005 and q['maxDet']<=1.99995 and q['minPlaneArea']>=.50005 and q['maxPlaneArea']<=1.99995)for q in r['rows']))
 out.append(r);(G/f'lower-source-contact-hypothesis-h{h:g}0200.json').write_text(json.dumps(dict(scope=__doc__,angle=angle,step=h,sourceBoneSHA=H(f.read_bytes()),rows=out,seconds=time.time()-ts,releaseReady=False),indent=2));print('contacts',h,thr,len(hyp),nc,sizes[order[:6]].tolist(),len(overlap),r.get('passingRows'),flush=True)
