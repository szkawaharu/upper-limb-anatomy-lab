"""Map the rejected broad chart's excess bone depth to original raw source
coordinates and compare same-bary stock directions. Use source-bound
feedback only, never its failed geometry as a new initial shape. Original
raw attachment/owner groups remain immutable."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,importlib.util,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
S=.00555;D=Path('../grid1400');G=Path('../grid1100');Q=Path('research/20270101-1100');R=Path('/tmp/stock-midpoint0030');H=lambda b:hashlib.sha256(b).hexdigest();tag='shared-contour-sourcefit1100';P=D/(tag+'-parts');rec=json.load(open(P/'receipt.json'));assert rec['allShapeAndOwnersPassed']
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
def rd(p,t,h,d=3):
 b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,d)
def bary(P,T):
 a=T[:,1]-T[:,0];b=T[:,2]-T[:,0];d=P-T[:,0];aa=np.einsum('ij,ij->i',a,a);ab=np.einsum('ij,ij->i',a,b);bb=np.einsum('ij,ij->i',b,b);ad=np.einsum('ij,ij->i',a,d);bd=np.einsum('ij,ij->i',b,d);den=aa*bb-ab*ab;u=(bb*ad-ab*bd)/den;v=(aa*bd-ab*ad)/den;return np.c_[1-u-v,u,v]
sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones']
ix={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl'};neigh=[]
for name,fn in bones.items():
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ix[p.stem]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(p));reader.Update();o=reader.GetOutput();a=vtk_to_numpy(o.GetPoints().GetData()).astype(float);B=np.c_[-(a[:,0]+14),1.7/S+a[:,2]-1341,a[:,1]+72+.08/S];BF=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);r=rig[name];rot=Rotation.from_quat(r['q']);bp=np.asarray(r['p'])/S;br=np.asarray(r['rest'])/S;neigh.append((name,B,BF,rot,bp,br))
rows=[];guides=[]
for r in rec['rows']:
 k=r['id'];V=rd(P/f'{k}-decoded.bin','<f8',r['decodedSHA'])/S;F=rd(P/f'{k}-faces.bin','<u4',r['facesSHA']);pa=rd(P/f'{k}-parents.bin','<u4',r['parentSHA'],1).ravel();X=rd(P/f'{k}-source-mm.bin','<f8',r['sourceMmSHA']);O=rd(P/f'{k}-source-original.bin','<f8',r['sourceWorldOrMmSHA']);O=np.c_[-(O[:,0]+14),1.7/S+O[:,2]-1341,O[:,1]+72+.08/S];OF=rd(P/f'{k}-source-faces.bin','<u4',r['sourceFacesSHA']);parent=np.fromfile(Path('../grid1500/deltoid-raw')/f'{k}-parent.bin','<u4');s=next(x for x in sr['source']if x['id']==k);w=rd(R/'reference'/s['files']['weights']['name'],'<f4',s['files']['weights']['sha'],1).ravel();st=pose['files'][k];stock=rd(R/st['name'],'<f4',st['sha']).astype(float)/S
 # All decoded vertices + child centroids. One deterministic original parent
 # for each vertex; all centroids carry the actual child parent.
 owners=np.full(len(V),len(OF),int);np.minimum.at(owners,F.ravel(),np.repeat(pa,3));assert (owners<len(OF)).all()
 Y=np.vstack([V,V[F].mean(1)]);XX=np.vstack([X,X[F].mean(1)]);PP=np.r_[owners,pa]
 for bone,B,BF,rot,bp,br in neigh:
  A=rot.inv().apply(Y-bp)+br;sel=np.flatnonzero(((A>=B.min(0)-1)&(A<=B.max(0)+1)).all(1))
  with nd.Mesh(B,BF)as M:
   d,fi,bc,fl,_=M.query(A[sel],threads=3);ds,_,_,fs,_=M.query(XX[sel],threads=3);reserve=np.maximum(-ds,0);ex=np.maximum(-d,0)-reserve;bad=np.flatnonzero((ex>.1)&(fl==0)&(fs==0));bins={}
   for i in bad:
    key=tuple(np.floor(XX[sel[i]]/3).astype(int))
    if key not in bins or ex[i]>ex[bins[key]]:bins[key]=i
   j=np.asarray(list(bins.values()),int);ii=sel[j];p0=PP[ii];b=bary(XX[ii],O[OF[p0]]);err=np.linalg.norm(np.einsum('ij,ijk->ik',b,O[OF[p0]])-XX[ii],axis=1);assert err.max(initial=0)<1e-6
   S0=np.einsum('ij,ijk->ik',b,stock[parent[OF[p0]]]);sd,_,_,sf,_=M.query(rot.inv().apply(S0-bp)+br,threads=3);stockEx=np.maximum(-sd,0)-reserve[j];pt=np.einsum('ij,ijk->ik',bc[j],B[BF[fi[j]]]);v=A[ii]-pt;L=np.linalg.norm(v,axis=1);grad=rot.apply(v/np.maximum(L[:,None],1e-20)*np.sign(d[j])[:,None]);wt=np.einsum('ij,ij->i',b,w[parent[OF[p0]]]);true=np.all(w[parent[OF[p0]]]==0,axis=1)|np.all(w[parent[OF[p0]]]==1,axis=1)
   for t,k0 in enumerate(j):
    guides.append(dict(muscle=k,bone=bone,sourceParent=int(p0[t]),sourceBary=b[t].tolist(),sourceMm=XX[ii[t]].tolist(),failedActualMm=Y[ii[t]].tolist(),sourceReserveMm=float(reserve[k0]),failedExtraMm=float(ex[k0]),sameRawBaryStockMm=S0[t].tolist(),stockExtraMm=float(stockEx[t]),stockUncertain=bool(sf[t]!=0 and abs(sd[t])>1e-6),outwardDirection=grad[t].tolist(),softProjectedGuideMm=(Y[ii[t]]+grad[t]*max(ex[k0]-.05,0)).tolist(),sourceWeight=float(wt[t]),allOwner=bool(true[t])))
   row=dict(muscle=k,bone=bone,samples=len(sel),sourceExtraOverP1=len(bad),dedup3mmGuides=len(j),maxFailedExtraMm=float(ex.max(initial=0)),sameStockTargetExtraOverP1=int((stockEx>.1).sum()),sameStockTargetUncertain=int(((sf!=0)&(abs(sd)>1e-6)).sum()),trueOwnerGuide=int(true.sum()),maxBaryErrorMm=float(err.max(initial=0)));rows.append(row);print(row,flush=True)
a=gzip.compress(json.dumps(guides,separators=(',',':')).encode(),mtime=0);(Q/'contour-fit-bone-guides1100.json.gz').write_bytes(a);z=dict(scope=__doc__,rows=rows,guideCount=len(guides),guideGzipSHA=H(a),releaseReady=False);(Q/'contour-fit-bone-guides1100.json').write_text(json.dumps(z,indent=2));print(z)
