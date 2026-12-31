"""Necessary source-relative clavicle contact at 105 induced by exact full-rank
owner support in different nested lattice sizes. No chart fitting or
owner change. If rank is deficient, strong-lock residual is a diagnostic
only and is not a necessary contact certificate. Actual raw owner and
inherited virtual owner points unchanged."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,math,importlib.util
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid1500');R=Path('/tmp/stock-component1000');P=D/'neighbor-raw1430';H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);S0=float(S);k='v59TrapMiddle'
w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');p=np.fromfile(P/f'{k}-parent.bin','<u4');X=np.fromfile(P/f'{k}-rawAtlas.bin','<f8').reshape(-1,3);W=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S0;C=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3);F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3)
def canonical(x):
 a,b,c=[Q(float(v))for v in x];return [-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S]
points=[canonical(x)for x in X[w[p]==1]]+[[Q(float(v))/S for v in x]for x in C[w==1]]
gs=Path('research/20261231-1000/component-grid1000.py').read_text();exec(gs[gs.index('def weights('):gs.index('def locks(')])
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Pts=np.r_[W,W[E].mean(1),W[F].mean(1)];raw=w[p]==1;trueMask=np.r_[raw,raw[E].all(1),raw[F].all(1)]
rig=next(r['meta']['bones']for r in json.load(open(R/'receipt.json'))['poses']if r['angle']==105);b=rig['scapula'];cl=rig['clavicle'];trans=lambda v,o:Rotation.from_quat(o['q']).apply(v-np.asarray(o['rest'])/S0)+np.asarray(o['p'])/S0;back=lambda v,o:Rotation.from_quat(o['q']).inv().apply(v-np.asarray(o['p'])/S0)+np.asarray(o['rest'])/S0;local=back(trans(Pts,b),cl)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));fn=Path('/tmp/atlas0530/FMA13322.stl');assert H(fn.read_bytes())==next(x['sha256']for x in atlas['verified']if x['id']=='FMA13322');rd=vtk.vtkSTLReader();rd.SetFileName(str(fn));rd.Update();q=rd.GetOutput();V=vtk_to_numpy(q.GetPoints().GetData()).astype(float);V=np.c_[-(V[:,0]+14),1.70/S0+V[:,2]-1341,V[:,1]+72+.08/S0];Fb=vtk_to_numpy(q.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(q)
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
bl=V.min(0);bh=V.max(0)
with nd.Mesh(V,Fb) as M:
 def depth(p):
  i=np.flatnonzero(((p>=bl)&(p<=bh)).all(1));d=np.zeros(len(p))
  if len(i):
   ds,_,_,fl,_=M.query(p[i],threads=3);assert not(((fl!=0)&(np.abs(ds)>1e-6)).any());d[i]=np.maximum(-ds,0)
  return d
 diff=depth(local)-depth(Pts)
rows=[];prime=2147483647
for h0 in [16,12,8,4,2]:
 lo0=np.floor(W.min(0)/h0)*h0-h0;hi=np.ceil(W.max(0)/h0)*h0+h0;n=np.rint((hi-lo0)/h0).astype(int)+1;lo=[Q(float(v))for v in lo0];h=Q(h0);support=set();rational=[]
 for x in points:
  t=[(x[i]-lo[i])/h for i in range(3)];c=[min(int(n[i])-2,t[i]//1)for i in range(3)];u=[t[i]-c[i]for i in range(3)];assert all(0<=v<=1 for v in u);order=sorted(range(3),key=lambda k:-u[k]);a,b,d=[u[k]for k in order];ww=[1-a,a-b,b-d,d];j=[(c[0]*int(n[1])+c[1])*int(n[2])+c[2]];stride=[int(n[1]*n[2]),int(n[2]),1]
  for k0 in order:j.append(j[-1]+stride[k0])
  row={int(i):v for i,v in zip(j,ww)if v};rational.append(row);support.update(row)
 ss=sorted(support);col={k:i for i,k in enumerate(ss)};B=[]
 for q in rational:
  den=math.lcm(*(v.denominator for v in q.values()));assert den%prime;row=[0]*len(ss)
  for k,v in q.items():row[col[k]]=int(v.numerator*(den//v.denominator))%prime
  B.append(row)
 rank=0;piv=[]
 for j in range(len(ss)):
  i=next((i for i in range(rank,len(B))if B[i][j]),None)
  if i is None:continue
  B[i],B[rank]=B[rank],B[i];v=B[rank][j];iv=pow(v,-1,prime);piv.append(v);B[rank]=[x*iv%prime for x in B[rank]]
  for i in range(rank+1,len(B)):
   if B[i][j]:
    v=B[i][j];B[i]=[(x-v*y)%prime for x,y in zip(B[i],B[rank])]
  rank+=1
 j,ww=weights(Pts,lo0,n,h0);sup=(np.isin(j,ss)|(ww<=1e-12)).all(1);bad=(diff>.1)&sup;non=bad&~trueMask
 r={'h':h0,'nodeCount':int(np.prod(n)),'supportNodes':len(ss),'exactRank':rank,'fullRank':rank==len(ss),'pivotProductModPrime':int(math.prod(piv)%prime),'supportSamples':int(sup.sum()),'fixedSupportAdverse':int(bad.sum()),'notActualOwnerAdverse':int(non.sum()),'actualRawOwnerAdverse':int((bad[:len(W)]&raw).sum()),'maxAdverseMm':float(diff[sup].max(initial=0)),'releaseReady':False};rows.append(r);print(r,flush=True)
(G/'middle-owner-support-resolution1530.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
