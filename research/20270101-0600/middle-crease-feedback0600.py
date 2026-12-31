"""From unchanged approved research base, collect fixed levator reciprocal
inside-point balls and source-support locks for any failed outside point.
Also retain clavicle balls. Not a relaxation or use of failed C as seed."""
from pathlib import Path
import json,hashlib,numpy as np,importlib.util
D=Path('../grid1400');G=Path('../grid0600');S=.00555;base='middle-shoulder-gap-b0130-hybrid';reject='middle-visible-crease0600-c-hybrid';A=D/(base+'-part');B=D/(reject+'-part')
qa=json.load(open(A/'receipt.json'));qb=json.load(open(B/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest()
def read(p,t,h,d=3):b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,d)
X=read(A/'middle-source-mm.bin','<f8',qa['sourceMmSHA']);F=read(A/'middle-faces.bin','<u4',qa['facesSHA']);pa=read(A/'middle-parents.bin','<u4',qa['parentSHA'],1).ravel();V0=read(A/'middle-decoded.bin','<f8',qa['decodedSHA'])/S;V1=read(B/'middle-decoded.bin','<f8',qb['decodedSHA'])/S;assert np.array_equal(F,read(B/'middle-faces.bin','<u4',qb['facesSHA']))
R=Path('/tmp/stock-broad0300');r=json.load(open(R/'receipt.json'));pose=next(x for x in r['poses']if x['angle']==135);k='v58Levator';st=next(x for x in r['source']if x['id']==k)
v=pose['files'][k];p=read(R/v['name'],'<f4',v['sha']).astype(float)/S;q=st['files']['faces'];T=read(R/'reference'/q['name'],'<u4',q['sha'])
lo=np.minimum(V0.min(0),V1.min(0))-.25;hi=np.maximum(V0.max(0),V1.max(0))+.25;ii=np.flatnonzero(((p[T].min(1)<=hi)&(p[T].max(1)>=lo)).all(1));T=T[ii];I=np.unique(T);E=np.unique(np.sort(T[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);P=np.vstack([p[I],p[E].mean(1),p[T].mean(1)]);P=P[((P>=lo)&(P<=hi)).all(1)]
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(V0,F)as M:d0,f0,c0,fl0,_=M.query(P,threads=4)
with nd.Mesh(V1,F)as M:d1,f1,c1,fl1,_=M.query(P,threads=4)
x=np.maximum(-d0,0);y=np.maximum(-d1,0);bad=y>np.maximum(x,.005)+1e-6;assert bad.sum()==175
use=((d0<0)|(abs(d0)<=.005))&(fl0==0);rows=[]
for i in np.flatnonzero(use):
 f=F[f0[i]];w=c0[i];C0=w@V0[f];source=w@X[f];rv=P[i]-C0;radius=max(abs(float(d0[i])),.005);assert np.linalg.norm(rv)<=radius+1e-8
 rows.append(dict(neighbor=k,source=source.tolist(),closest=C0.tolist(),query=P[i].tolist(),r=rv.tolist(),radius=radius,baselineDepth=float(-d0[i]),failedC=bool(bad[i]),face=int(f0[i]),bary=w.tolist()))
outside=np.flatnonzero(bad&~use);ps=np.unique(np.r_[pa[f0[outside]],pa[f1[outside]]])
z=np.load('research/20270101-0130/middle-shoulder-gap-b0130.npz');s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
if len(ps):
 v=X[np.unique(F[np.isin(pa,ps)])];j,b=weights(v,z['lo'],z['n'],4);locks=np.setdiff1d(np.unique(j[b>1e-12]),z['pinScapula'])
else:locks=np.empty(0,int)
cl=json.load(open(G/'middle-clavicle-reciprocal-ball0600.json'));q=dict(scope=__doc__,base=base,failedC=int(bad.sum()),outsideFailed=len(outside),outsideParents=ps.tolist(),temporaryLocks=locks.tolist(),baselineInsideOrNearWitnesses=len(rows),rows=cl['rows']+rows,releaseReady=False);(G/'middle-crease-combined-ball0600.json').write_text(json.dumps(q,indent=2));print({k:v for k,v in q.items()if k!='rows'})
