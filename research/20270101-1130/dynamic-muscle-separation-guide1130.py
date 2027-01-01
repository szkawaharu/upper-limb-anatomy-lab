"""Build fresh separating-plane guidance from independently verified exact
source-separated triangle-contact witnesses of the current chart. The
current failed geometry is used for diagnostic plane direction ONLY, not
as a new solver seed. Recompute identities at every accepted numerical
stage, not only prior ledger. Source original owners stay fixed."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys
D=Path('../grid1400');G=Path('../grid1130');Q=Path('research/20270101-1130');R=Path('/tmp/stock-midpoint0030');tag=sys.argv[1];P=D/(tag+'-parts');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();receipt=json.load(open(P/'receipt.json'));audit=json.load(open(P/'contact-receipt2030.json'));assert receipt['allShapeAndOwnersPassed']and audit['unresolved']==0
z=np.load(D/(tag+'.npz'));true=np.union1d(z['pinScapula'],z['pinHumerus']);s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135);assert sr['allPassed']
def rd(p,t,h,d=3):
 b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,d)
def sat(T0,U):
 ea=T0[[1,2,0]]-T0;eb=U[[1,2,0]]-U;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1]);ax=np.r_[na[None,:],nb[None,:],np.cross(ea[:,None,:],eb[None,:,:]).reshape(-1,3),np.cross(na,ea),np.cross(nb,eb)];ln=np.linalg.norm(ax,axis=1);ax=ax[ln>1e-12]/ln[ln>1e-12,None];assert len(ax);A=T0@ax.T;B=U@ax.T;g1=B.min(0)-A.max(0);g2=A.min(0)-B.max(0);k=int(np.argmax(np.r_[g1,g2]));sgn=1 if k<len(ax)else-1;return float(g1[k]if sgn==1 else g2[k-len(ax)]),ax[k%len(ax)]*sgn
parts={}
for q in receipt['rows']:
 k=q['id'];X=rd(P/f'{k}-source-mm.bin','<f8',q['sourceMmSHA']);V=rd(P/f'{k}-decoded.bin','<f8',q['decodedSHA'])/S;F=rd(P/f'{k}-faces.bin','<u4',q['facesSHA']);p=rd(P/f'{k}-parents.bin','<u4',q['parentSHA'],1).ravel();j,w=weights(X,z['lo'],z['n'],float(z['step']));ownerSupport=(w*np.isin(j,true)).sum(1);parts[k]=(X,V,F,p,ownerSupport)
rows=[];guides=[]
for a in audit['rows']:
 if not a['newSourceSeparatedParentPairs']:continue
 k,l=a['A'],a['B'];assert k in parts and l not in parts # current chart's internal pairs remain zero
 q=json.load(gzip.open(P/f'{k}--{l}-ledger.json.gz'));assert len(q['witnesses'])==a['newSourceSeparatedParentPairs'];X,V,F,p,own=parts[k]
 r=next(x for x in sr['source']if x['id']==l);v=rd(R/pose['files'][l]['name'],'<f4',pose['files'][l]['sha']).astype(float)/S;f=rd(R/'reference'/r['files']['faces']['name'],'<u4',r['files']['faces']['sha']);seen={};depth=[];locked=partly=amb=0;ownerMax=0.
 for b in q['witnesses']:
  i,j=int(b['childA']),int(b['childB']);assert p[i]==b['parentA']and j==b['parentB'];ids=F[i];A=V[ids];B=v[f[j]];gap,axis=sat(A,B)
  if gap>1e-8:amb+=1;continue
  clearance=max(.05-gap,.05);depth.append(clearance);source=X[ids];cent=source.mean(0);support=own[ids];locked+=int(np.all(support>=1-1e-12));partly+=int(np.any(support>=1-1e-12));ownerMax=max(ownerMax,float(support.max()))
  # Plane is a proposed soft/LP guard: axis dot posed point <= plane.
  # Feasibility and new exact contacts must be independently checked.
  plane=float((B@axis).min()-.05);need=np.maximum(A@axis-plane,0)
  key=tuple(np.floor(cent/3).astype(int));g=dict(muscle=k,neighbor=l,sourceParent=int(p[i]),neighborParent=j,sourceCentroidMm=cent.tolist(),sourceVerticesMm=source.tolist(),planeAxis=axis.tolist(),planeUpperMm=plane,proposedCorrectionMm=need.tolist(),rawTrueOwnerSupport=support.tolist(),satGapMm=gap)
  if key not in seen or clearance>seen[key][0]:seen[key]=(clearance,g)
 for _,g in seen.values():guides.append(g)
 rows.append(dict(muscle=k,neighbor=l,exactSourceSeparatedParentPairs=len(q['witnesses']),numericallyAmbiguousPlanes=amb,allTrueOwnerTriangles=locked,anyFullyOwnerVertex=partly,maxTrueOwnerSupport=ownerMax,dedup3MmGuides=len(seen),proposedClearanceQuantilesMm=np.quantile(depth,[0,.25,.5,.75,.95,1]).tolist()if depth else []))
a=gzip.compress(json.dumps(guides,separators=(',',':')).encode(),mtime=0);(G/(tag+'-dynamic-separating-guides.json.gz')).write_bytes(a)
r=dict(scope=__doc__,tag=tag,rows=rows,guideCount=len(guides),guideSHA=H(a),releaseReady=False);(G/(tag+'-dynamic-separating-guides.json')).write_text(json.dumps(r,indent=2));print(r)
