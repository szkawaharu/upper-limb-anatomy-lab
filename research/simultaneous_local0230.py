"""Independent exact-rounded simultaneous 90° latissimus/pectoral-abdomen
small research patches. Original stock source hashes, owner positions, 
all global source face/edge ratios and two changed surfaces' mutual triangle
pairs verified. Static-only nonworsening, not full quality or release."""
from pathlib import Path as P
import numpy as np,json,hashlib,sys,struct,subprocess,vtk
W=P('recovery1229-0230');D=P('recovery1228-2330/fresh-source');S=P('recovery1228-2330/fresh-replay');A=W/'contact-cuts';J=lambda p:json.loads(p.read_text());H=lambda b:hashlib.sha256(b).hexdigest();N=lambda v:np.linalg.norm(v,axis=-1);s=.00555
sr={x['id']:x for x in J(D/'receipt.json')['source']};pose=next(q for q in J(S/'receipt.json')['poses']if q['angle']==90);ci=J(A/'receipt.json');assert ci['complete'];reg={};rows=[]
def read(id,key,typ):
 r=sr[id]['files'][key];b=(D/r['name']).read_bytes();assert H(b)==r['sha'];return np.frombuffer(b,typ)
def area(x,F):return N(np.cross(x[F[:,1]]-x[F[:,0]],x[F[:,2]]-x[F[:,0]]))
def vol(x,F):
 z=(x-x.mean(0))[F];return np.einsum('ij,ij->i',z[:,0],np.cross(z[:,1],z[:,2])).sum()/6
de=lambda a:np.maximum(.5-a,0)+np.maximum(a-2,0)
for id in ['v60PecAbd','v59Lat']:
 X=read(id,'rest','<f4').reshape(-1,3).astype(float)/s;F=read(id,'faces','<u4').reshape(-1,3).astype(int);w=read(id,'weights','<f4');pin=(w==0)|(w==1);p=pose['files'][id];b=(S/p['name']).read_bytes();assert H(b)==p['sha'];Q=np.frombuffer(b,'<f4').reshape(-1,3);accepted=next(q for q in ci['rows']if q['id']==id)['accepted'][0];c=(A/accepted['file']).read_bytes();assert H(c)==accepted['sha'];B=np.frombuffer(c,'<f4').reshape(-1,3);changed=(B!=Q).any(1);assert np.array_equal(B[pin],Q[pin]);Y=Q.astype(float)/s;Z=B.astype(float)/s;reg[id]=(X,F,Y,Z,changed)
 E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);ar=area(X,F);el=N(X[E[:,1]]-X[E[:,0]]);a=area(Y,F)/ar;aa=area(Z,F)/ar;e=N(Y[E[:,1]]-Y[E[:,0]])/el;ee=N(Z[E[:,1]]-Z[E[:,0]])/el
 delta=np.c_[np.flatnonzero(changed),B.view('<u4')[changed].astype(np.uint64)].tolist()
 row={'id':id,'baseSHA':H(b),'candidateSHA':H(c),'facesSHA':sr[id]['files']['faces']['sha'],'restSHA':sr[id]['files']['rest']['sha'],'weightsSHA':sr[id]['files']['weights']['sha'],'vertices':len(X),'faces':len(F),'originalPins':int(pin.sum()),'changed':int(changed.sum()),'affectedFaces':int(changed[F].any(1).sum()),'maxMoveMm':float(N(Z-Y).max()),'newArea':int(((de(a)==0)&(de(aa)>0)).sum()),'worseArea':int((de(aa)>de(a)+1e-5).sum()),'newEdge':int(((de(e)==0)&(de(ee)>0)).sum()),'worseEdge':int((de(ee)>de(e)+1e-5).sum()),'stockVolumeRatio':float(vol(Y,F)/vol(X,F)),'candidateVolumeRatio':float(vol(Z,F)/vol(X,F)),'deltaUint32':delta}
 assert not any(row[k]for k in ('newArea','worseArea','newEdge','worseEdge'));rows.append(row);print({k:v for k,v in row.items()if k!='deltaUint32'},flush=True)
mod=P('user-review-1222/2230/original-guards');sys.path.insert(0,str(mod));ns={};pr=mod/'linear_swept_separation.py';exec(compile(pr.read_text().replace('from rtree.index import Index,Property',''),str(pr),'exec'),ns);cert=ns['certify_batch'];EPS=ns['EPS'];exe=P('recovery1530/work/cross_bvh')
t=P('recovery1227-2300/work/center_mutual2300.py').read_text();a=t.index('def pairs(');b=t.index('def report(',a);exec(compile(t[a:b],'independent local pair bvh','exec'))
X,F,Q,Y,C=reg['v60PecAbd'];X2,G,Q2,Y2,C2=reg['v59Lat'];affected=np.arange(len(F));rest,ru,_=hits(X,F,X2,G);base,bu,_=hits(Q,F,Q2,G);cur,cu,_=hits(Y,F,Y2,G)
p={'sourcePairs':len(rest),'stockPairs':len(base),'candidatePairs':len(cur),'sourceNewStock':len(base-rest),'sourceNewCandidate':len(cur-rest),'newVsStock':len(cur-base),'removedVsStock':len(base-cur),'newUnknownVsStock':len((cu-cur)-(bu-base)),'newPairs':[list(x)for x in sorted(cur-base)]};print('SIMULTANEOUS',p,flush=True)
out={'scope':__doc__,'artifact':18072838218,'zipSHA':H((W/'contact-cuts.zip').read_bytes()),'receiptSHA':H((A/'receipt.json').read_bytes()),'rows':rows,'pair':p,'staticRelativePairPassed':p['newVsStock']==0 and p['newUnknownVsStock']==0,'releaseReady':False};(W/'simultaneous-local-proof.json').write_text(json.dumps(out,indent=2))
