"""Identify excess humeral-bone intersection on exact shared mid/post
deltoid chart material. Source-aware signed depth, true owner and prior
temporary support are retained. Separate outward clearance guide only,
not anatomical reassignment or visibility hiding."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid0400');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();base='direct-broad-normal0000';P=D/(base+'-parts');r=json.load(open(P/'receipt.json'));z=np.load(D/(base+'.npz'));owners=np.union1d(z['pinHumerus'],z['pinScapula']);fixed=np.union1d(owners,np.setdiff1d(z['posteriorFrozenNodes'],z['locallyReleasedPosteriorNodes']));h=float(z['step']);n=z['n']
rig=next(a['meta']['bones']['humerus']for a in json.load(open('/tmp/stock-component1000/receipt.json'))['poses']if a['angle']==135);rot=Rotation.from_quat(rig['q']);bp=np.array(rig['p'])/S;br=np.array(rig['rest'])/S
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));a=next(x for x in atlas['verified']if x['id']=='FMA23130');p=Path('/tmp/atlas0530/FMA23130.stl');assert H(p.read_bytes())==a['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(p));reader.Update();o=reader.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);B=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];BF=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd);s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
rows=[];summary=[]
with nd.Mesh(B,BF)as M:
 for t in r['rows']:
  k=t['id']
  def rd(fn,typ,key):b=(P/f'{k}-{fn}.bin').read_bytes();assert H(b)==t[key];return np.frombuffer(b,typ).reshape(-1,3)
  X=rd('source-mm','<f8','sourceMmSHA');Y=rd('decoded','<f8','decodedSHA')/S;F=rd('faces','<u4','facesSHA');Yb=rot.inv().apply(Y-bp)+br;lo=B.min(0)-.3;hi=B.max(0)+.3;ix=np.flatnonzero(((Yb[F].min(1)<=hi)&(Yb[F].max(1)>=lo)).all(1));I=np.unique(F[ix]);E=np.unique(np.sort(F[ix][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda a:np.vstack([a[I],a[E].mean(1),a[F[ix]].mean(1)]);XX=sample(X);YY=sample(Y);Q=rot.inv().apply(YY-bp)+br
  ds,_,_,fs,_=M.query(XX,threads=4);dp,fi,bc,fp,_=M.query(Q,threads=4);reserve=np.maximum(-ds,0);extra=np.maximum(-dp,0)-reserve;rel=Q-np.einsum('ij,ijk->ik',bc,B[BF[fi]]);nr=np.linalg.norm(rel,axis=1);normal=rot.apply(rel/np.maximum(nr[:,None],1e-30)*np.sign(dp)[:,None]);j,w=weights(XX,z['lo'],n,h);f=(w*~np.isin(j,fixed)).sum(1);true=(w*~np.isin(j,owners)).sum(1);bad=(extra>.1);unc=((fs!=0)&(abs(ds)>1e-6))|((fp!=0)&(abs(dp)>1e-6))
  feasible=bad&~unc&(f>1e-8)&(nr>1e-10);seen=set();out=[]
  for i in np.argsort(-extra):
   if not feasible[i]:continue
   cell=tuple(np.floor(XX[i]/1.5).astype(int))
   if cell in seen:continue
   seen.add(cell);out.append(dict(muscle=k,bone='humerus',source=XX[i].tolist(),current=YY[i].tolist(),safeDelta=(normal[i]*min(max(extra[i]-.085,.015),.5)).tolist(),safeAlpha=1.,weight=float(min(extra[i],5)*f[i]),poseDistanceMm=float(abs(dp[i])),sourceDepthMm=float(reserve[i]),posedDepthMm=float(max(-dp[i],0)),sourceSeparationIncreaseMm=float(extra[i]),freeWeight=float(f[i])))
   if len(out)>=120:break
  rows+=out;rec=dict(muscle=k,points=len(XX),adverse=int(bad.sum()),uncertain=int(unc.sum()),maxExtraMm=float(extra.max(initial=0)),adverseTrueOwnerFullyFixed=int((bad&(true<=1e-8)).sum()),adverseAllFixed=int((bad&(f<=1e-8)).sum()),feasible=int(feasible.sum()),maxFixedExtraMm=float(extra[bad&(f<=1e-8)].max(initial=0)),maxFreeExtraMm=float(extra[feasible].max(initial=0)),guideCount=len(out));summary.append(rec);print(rec,flush=True)
q=dict(scope=__doc__,candidate=base,sourceOwnerNodes=len(owners),temporaryFixedNodes=len(fixed),rows=rows,summary=summary,releaseReady=False);(G/'deltoid-humerus-clearance-guide0400.json').write_text(json.dumps(q,indent=2))
