"""Read-only diagnostic rigid source-conforming chart seeds for high135
rhomboid major. No original exact endpoint weights or ownership changed;
original weight field retained as soft motion guide. Compare only as
alternative initial states for contact clearance; no anatomy claim."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
D=Path('../grid1400');R=Path('/tmp/stock-component1000');P=D/'neighbor-raw1430';S=.00555;G=Path('../grid1900');G.mkdir(exist_ok=True);h=8.;H=lambda b:hashlib.sha256(b).hexdigest()
sr=json.load(open(R/'receipt.json'));k='v58RhomboidMajor';p=next(x for x in sr['source']if x['id']==k);pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones']['scapula'];rot=Rotation.from_quat(rig['q']);rest=np.asarray(rig['rest'])/S;pos=np.asarray(rig['p'])/S
def rd(path,t,hash):
 b=path.read_bytes();assert H(b)==hash;return np.frombuffer(b,t)
X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;w=rd(R/'reference'/p['files']['weights']['name'],'<f4',p['files']['weights']['sha']);assert not np.any((w==0)|(w==1));par=np.fromfile(P/f'{k}-parent.bin','<u4');c=rd(R/'reference'/p['files']['rest']['name'],'<f4',p['files']['rest']['sha']).reshape(-1,3)/S;q=rd(R/pose['files'][k]['name'],'<f4',pose['files'][k]['sha']).reshape(-1,3)/S;guide=X+q[par]-c[par];skin=X+(rot.apply(X-rest)+pos-X)*w[par,None]
lo=np.floor(np.r_[X,c].min(0)/h)*h-h;hi=np.ceil(np.r_[X,c].max(0)/h)*h+h;n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo
rows=[]
for a in [0.,.05,.1,.15,.2,.25,.3,.4,.5,.6]:
 rr=Rotation.from_rotvec(rot.as_rotvec()*a);p0=rest+a*(pos-rest);A=rr.apply(node-rest)+p0;x=rr.apply(X-rest)+p0;label=f'major-rigid{a:g}-a135-h8-1900';np.savez_compressed(D/(label+'.npz'),lo=lo,n=n,step=h,field=A,referenceRotation=rr.as_matrix(),pinTrunk=np.empty(0,int),pinScapula=np.empty(0,int));rows.append(dict(tag=label,fraction=a,stockGuideRMSMm=float(np.sqrt(np.mean(np.sum((x-guide)**2,axis=1)))),weightGuideRMSMm=float(np.sqrt(np.mean(np.sum((x-skin)**2,axis=1)))),sourceWeightSHA=p['files']['weights']['sha'],fieldSHA=H(A.tobytes())))
(G/'major-high-rigid1900.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2));print(rows)
