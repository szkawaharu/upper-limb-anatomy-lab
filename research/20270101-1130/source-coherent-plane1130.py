"""Alternative separating directions for actual exact contacts using original
source-separated SAT direction transported in the fixed neighbor triangle
frame. Diagnostic only; no source-owner change, no actual geometry output."""
from pathlib import Path
import json,gzip,hashlib,sys,numpy as np
D=Path('../grid1400');G=Path('../grid1130');R=Path('/tmp/stock-midpoint0030');P=Path('../grid1500/deltoid-raw');S=.00555;tag=sys.argv[1];H=lambda b:hashlib.sha256(b).hexdigest();z=np.load(D/(tag+'.npz'));g=json.load(gzip.open(G/(tag+'-dynamic-separating-guides.json.gz')));sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135)
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
def read(q,p,t):
 b=(p/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,t).reshape(-1,3)
def frame(T):
 x=T[1]-T[0];x/=np.linalg.norm(x);z=np.cross(x,T[2]-T[0]);z/=np.linalg.norm(z);y=np.cross(z,x);return np.stack([x,y,z],axis=1)
def axes(T,U):
 ea=T[[1,2,0]]-T;eb=U[[1,2,0]]-U;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1]);A=np.r_[na[None,:],nb[None,:],np.cross(ea[:,None,:],eb[None,:,:]).reshape(-1,3),np.cross(na,ea),np.cross(nb,eb)];L=np.linalg.norm(A,axis=1);return A[L>1e-12]/L[L>1e-12,None]
def best(T,U,preferred=None,cos=.7):
 A=axes(T,U);A=np.r_[A,-A]
 if preferred is not None:
  A=np.r_[A[(A@preferred)>=cos],preferred[None,:]]
 gaps=(U@A.T).min(0)-(T@A.T).max(0);i=np.argmax(gaps);return float(gaps[i]),A[i]
raw={};neighbor={}
for k in ['v60DeltMid','v60DeltPost']:
 X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);raw[k]=(X,F)
for k in sorted(set(q['neighbor']for q in g)):
 r=next(x for x in sr['source']if x['id']==k);X=read(r['files']['rest'],R/'reference','<f4').astype(float)/S;F=read(r['files']['faces'],R/'reference','<u4');V=read(pose['files'][k],R,'<f4').astype(float)/S;neighbor[k]=(X,V,F)
out=[];align=[];gap0=[];gap1=[];nonsep=0
for q in g:
 X,F=raw[q['muscle']];B,V,BF=neighbor[q['neighbor']];U=B[BF[q['neighborParent']]];W=V[BF[q['neighborParent']]];so=X[F[q['sourceParent']]];gs,a0=best(so,U)
 if gs<=1e-8:nonsep+=1 # original exact separation can be near below numerical threshold; retain existing plane for ambiguity
 source=np.array(q['sourceVerticesMm']);j,w=weights(source,z['lo'],z['n'],float(z['step']));Y=np.einsum('ij,ijk->ik',w,z['field'][j]);pref=frame(W)@frame(U).T@a0;pref/=np.linalg.norm(pref);gp,a1=best(Y,W,pref,.7)if gs>1e-8 else (q['satGapMm'],np.array(q['planeAxis']))
 plane=float((W@a1).min()-.05);need=np.maximum(Y@a1-plane,0);r=dict(q);r.update(planeAxis=a1.tolist(),planeUpperMm=plane,proposedCorrectionMm=need.tolist(),originalPlaneAxis=q['planeAxis'],sourceSATGapMm=gs,transportedSourceAxis=pref.tolist(),sourceAlignedGapMm=gp,sourceAlignedAxisDotOriginal=float(np.dot(a1,q['planeAxis'])));out.append(r);align.append(r['sourceAlignedAxisDotOriginal']);gap0.append(q['satGapMm']);gap1.append(gp)
b=gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0);(G/(tag+'-source-coherent-guides.json.gz')).write_bytes(b);r=dict(scope=__doc__,tag=tag,guides=len(g),sourceAmbiguous=nonsep,alternativeAxesOver90Deg=int((np.array(align)<0).sum()),priorRequiredTranslationMm=np.quantile(.05-np.array(gap0),[0,.25,.5,.75,1]).tolist(),sourceAlignedRequiredTranslationMm=np.quantile(.05-np.array(gap1),[0,.25,.5,.75,1]).tolist(),archiveSHA=H(b),releaseReady=False);(G/(tag+'-source-coherent-guides.json')).write_text(json.dumps(r,indent=2));print(r)
