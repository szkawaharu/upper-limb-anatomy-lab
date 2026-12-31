"""Signed source-reserve lower trapezius→scapula guide on exact closed
raw ambient chart. Reduce measured excess penetration, not force
anatomic attachment or hide exposed bone. Conservative small shifts."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,sys
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid0300');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();tag=sys.argv[1];P=D/(tag+'-part');q=json.load(open(P/'receipt.json'))
def read(fn,t,h):b=(P/fn).read_bytes();assert H(b)==q[h];return np.frombuffer(b,t).reshape(-1,3)
X=read('lower-source-mm.bin','<f8','sourceMmSHA');Y=read('lower-decoded.bin','<f8','decodedSHA')/S;F=read('lower-faces.bin','<u4','facesSHA');z=np.load(D/(tag+'.npz'))
rr=json.load(open('/tmp/stock-broad0300/receipt.json'));b=next(x['meta']['bones']['scapula']for x in rr['poses']if x['angle']==60);rot=Rotation.from_quat(b['q']);bp=np.asarray(b['p'])/S;br=np.asarray(b['rest'])/S
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));a=next(x for x in atlas['verified']if x['id']=='FMA13395');f=Path('/tmp/atlas0530/FMA13395.stl');assert H(f.read_bytes())==a['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(f));rd.Update();o=rd.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];Fb=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
Ybone=rot.inv().apply(Y-bp)+br;lo=V.min(0)-.5;hi=V.max(0)+.5;ii=np.flatnonzero(((Ybone[F].min(1)<=hi)&(Ybone[F].max(1)>=lo)).all(1));ids=np.unique(F[ii]);E=np.unique(np.sort(F[ii][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda x:np.vstack([x[ids],x[F[ii]].mean(1),x[E].mean(1)]);XX=sample(X);YY=sample(Y);Q=rot.inv().apply(YY-bp)+br
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(V,Fb)as M:ds,_,_,fs,_=M.query(XX,threads=4);dp,fi,bc,fp,_=M.query(Q,threads=4)
reserve=np.maximum(-ds,0);extra=np.maximum(-dp,0)-reserve;rel=Q-np.einsum('ij,ijk->ik',bc,V[Fb[fi]]);nr=np.linalg.norm(rel,axis=1);normal=rot.apply(rel/np.maximum(nr[:,None],1e-30)*np.sign(dp)[:,None])
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
hi=z['lo']+float(z['step'])*(z['n']-1);inside=((XX>=z['lo'])&(XX<=hi)).all(1);j,w=weights(np.clip(XX,z['lo'],hi),z['lo'],z['n'],float(z['step']));free=(w*~np.isin(j,z['pinTrunk'])).sum(1)*inside;rows=[];seen=set();cap=int(sys.argv[2])if len(sys.argv)>2 else 250
for i in np.argsort(-extra):
 if extra[i]<=.085 or fs[i] or fp[i] or free[i]<=1e-8 or nr[i]<1e-10:continue
 b=tuple(np.floor(XX[i]/1.5).astype(int))
 if b in seen:continue
 seen.add(b);d=normal[i]*min(max(extra[i]-.085,.015),.5);rows.append(dict(source=XX[i].tolist(),current=YY[i].tolist(),safeDelta=d.tolist(),weight=float(min(extra[i],4)),sourceDepthMm=float(reserve[i]),posedDepthMm=float(max(-dp[i],0)),additionalDepthMm=float(extra[i]),freeWeight=float(free[i])))
 if len(rows)>=cap:break
rec=dict(scope=__doc__,candidate=tag,rows=rows,points=len(XX),adverseAbove0p1=int((extra>.1).sum()),maxExtraMm=float(extra.max()),uncertain=int(((fs!=0)|(fp!=0)).sum()),releaseReady=False);(G/'lower-localh8-guide-a60-0300.json').write_text(json.dumps(rec,indent=2));print({k:v for k,v in rec.items()if k!='rows'},'guide',len(rows))
