"""Rebind the actual visible posterior-deltoid proximal guide to the immutable raw
material source, distinguish original true owner support from coarse temporary
locks. Compare stock and previous rejected actual raw chart at identical
source-related bone points; no seed adoption. Disjoint H6-aligned patch
freedom screen only, not a solved material chart or a coverage requirement."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,importlib.util
from scipy.spatial.transform import Rotation
P=Path('/tmp/stock-midpoint0030');D=Path('../grid1500/deltoid-raw');C=Path('../grid1030/d3');R=Path('research/20270101-1030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
sr=json.load(open(P/'receipt.json'));assert sr==json.load(gzip.open('research/20270101-0030/stock-midpoint-receipt0030.json.gz'));pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones'];srcRaw=json.load(open(D/'receipt.json'));assert all(x['materialOK']and x['sourceExact']for x in srcRaw['rows'])
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
def stock(n):
 r=next(x for x in sr['source']if x['id']==n)
 def rd(q,p,t,d=3):b=(p/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,t).reshape(-1,d)
 return rd(r['files']['rest'],P/'reference','<f4').astype('f8')/S,rd(pose['files'][n],P,'<f4').astype('f8')/S,rd(r['files']['faces'],P/'reference','<u4'),rd(r['files']['weights'],P/'reference','<f4',1).ravel()
owners=[];topo=[];raw={}
for n in ['v60DeltMid','v60DeltPost']:
 X,V,F,w=stock(n);Y=np.fromfile(D/(n+'-rest64.bin'),'<f8').reshape(-1,3)/S;G=np.fromfile(D/(n+'-faces.bin'),'<u4').reshape(-1,3);pa=np.fromfile(D/(n+'-parent.bin'),'<u4');wr=w[pa];assert len(wr)==len(Y)
 owner=(wr==0)|(wr==1);virtual=(w==0)|(w==1);owners.extend([Y[owner],X[virtual]])
 def inc(f):e=np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,c=np.unique(e,axis=0,return_counts=True);return {str(int(v)):int(n)for v,n in zip(*np.unique(c,return_counts=True))}
 topo.append(dict(kind=n,stockEdgeIncidence=inc(F),rawEdgeIncidence=inc(G),rawOwnerVertices=int(owner.sum()),virtualOwnerPoints=int(virtual.sum()),rawSourceSHA=H(Y.tobytes()),rawFacesSHA=H(G.tobytes())))
 raw[n]=(Y,G,wr,X,V,F,w)
owners=np.concatenate(owners)
q=json.load(gzip.open(R/'deltoid-rim-witness1030.json.gz'));g=[x for x in q if x['muscle']=='v60DeltPost'and x['bone']=='scapula'and abs(x['sourceSignedMm'])<=1 and x['actualSignedMm']>2 and x['actualSignedMm']-x['sourceSignedMm']>1 and not x['uncertain']];assert len(g)==161
X0=np.array([x['sourceMm']for x in g]);Y,G,wr,X,V,F,w=raw['v60DeltPost']
with nd.Mesh(Y,G)as M:d,fi,bc,flag,_=M.query(X0)
Xr=np.einsum('ij,ijk->ik',bc,Y[G[fi]]);rw=np.einsum('ij,ij->i',bc,wr[G[fi]]);rawOwnerAll=((wr[G[fi]]==0).all(1)|(wr[G[fi]]==1).all(1))
# Original scapula source closest surface, same rigid frame after elevation.
a={x['id']:x for x in json.load(gzip.open('research/20261231-0300/atlas-receipt0300.json.gz'))['verified']};b=(Path('/tmp/atlas0530')/'FMA13395.stl').read_bytes();assert H(b)==a['FMA13395']['sha256'];n=int.from_bytes(b[80:84],'little');dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);vv=np.frombuffer(b,dtype=dt,offset=84,count=n)['v'].astype(float).reshape(-1,3);u,BF=np.unique(vv,axis=0,return_inverse=True);BF=BF.reshape(-1,3).astype('<u4');BX=np.c_[-(u[:,0]+14),1.70/S+u[:,2]-1341,u[:,1]+72+.08/S]
with nd.Mesh(BX,BF)as M:ds,bi,bb,sf,_=M.query(Xr)
BS=np.einsum('ij,ijk->ik',bb,BX[BF[bi]]);r=rig['scapula'];BP=Rotation.from_quat(r['q']).apply(BS-np.array(r['rest'])/S)+np.array(r['p'])/S
with nd.Mesh(V,F)as M:sd,_,_,sflag,_=M.query(BP)
m=json.load(open(C/'manifest.json'));row=next(x for x in m['rows']if x['kind']=='v60DeltPost'and x['mode']=='pose-135')
def rd(k,h,t):b=(C/row[k]).read_bytes();assert H(b)==row[h];return np.frombuffer(b,t).reshape(-1,3)
rawAct=rd('hi','highSHA','<f4').astype('f8')+rd('lo','lowSHA','<f4').astype('f8');assert H(rawAct.tobytes())==row['decodedSHA'];rawAct/=S;GF=rd('f','facesSHA','<u4')
with nd.Mesh(rawAct,GF)as M:dd,_,_,df,_=M.query(BP)
# Patch disjoint from prior humeral H3 patch. Raw and virtual owner supports from BOTH muscles remain fixed.
z=np.load('research/20270101-0400/deltoid-humerus-clearance-b0400.npz');med=np.load('research/20270101-0400/deltoid-humerus-localh3-base-b0400.npz')
lo=np.array([84.,282.,48.]);hi=np.array([150.,318.,90.]);assert np.all(Xr>lo)and np.all(Xr<hi) and np.all((lo-z['lo'])/6==np.round((lo-z['lo'])/6));assert np.any(hi<med['lo'])
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
prior=np.union1d(np.union1d(z['pinScapula'],z['pinHumerus']),np.setdiff1d(z['posteriorFrozenNodes'],z['locallyReleasedPosteriorNodes']))
ol=((owners>=lo)&(owners<=hi)).all(1)
Q=lambda x:np.quantile(x,[0,.1,.25,.5,.75,.9,1]).tolist()if len(x) else []
rows=[]
for h in [6.,3.,2.]:
 n=((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;bd=((node==lo)|(node==hi)).any(1);j,w=weights(owners[ol],lo,n,h);fix=np.union1d(np.flatnonzero(bd),np.unique(j[w>1e-12]));jc,wc=weights(node,z['lo'],z['n'],6.);allfix=np.union1d(fix,np.flatnonzero((np.isin(jc,prior)&(wc>1e-12)).any(1)));ix,ww=weights(Xr,lo,n,h)
 for kind,ids in [('sourceOwnersAndBoundary',fix),('alsoCoarsePriorTemporarySupport',allfix)]:
  fw=(ww*~np.isin(ix,ids)).sum(1);rows.append(dict(stepMm=h,policy=kind,nodes=len(node),fixed=len(ids),free=len(node)-len(ids),guideFullyLocked=int((fw<1e-12).sum()),guideFreeWeightOverP25=int((fw>.25).sum()),guideFreeWeightQuantiles=Q(fw)))
valid=(flag==0)&(sf==0)&(df==0)&(sflag==0)
# Preserve the raw source point and same owner-frame target; no source
# coordinate or ownership change. Reference actual D3 rejected comparison
# distances separately, never use that rejected shape as a seed.
target=Rotation.from_quat(r['q']).apply(Xr-np.array(r['rest'])/S)+np.array(r['p'])/S
out=[]
for i,x in enumerate(g):
 yaw=x['yaw']*np.pi/180;pit=.075;z=np.array([np.sin(yaw)*np.cos(pit),np.sin(pit),np.cos(yaw)*np.cos(pit)]);z/=np.linalg.norm(z);ex=np.cross([0,1,0],z);ex/=np.linalg.norm(ex);ey=np.cross(z,ex);dp=target[i]-np.array(x['posedMm']);screen=np.array([dp@ex,-dp@ey])*S*620/.8;vec=np.array(x['bonePixel'])-np.array(x['pixel']);align=float(screen@vec/max(np.linalg.norm(vec),1e-12))
 out.append(dict(view=x['yaw'],rawSourceTriangle=int(fi[i]),rawBary=bc[i].tolist(),rawSourceMm=Xr[i].tolist(),targetSourceScapulaFrameMm=target[i].tolist(),rawWeight=float(rw[i]),rawAllOwner=bool(rawOwnerAll[i]),sourceScapulaClosestMm=BS[i].tolist(),actualSameSourceScapulaPointMm=BP[i].tolist(),sourceSignedMm=float(ds[i]),previousStockSignedMm=float(sd[i]),previousRejectedRawSignedMm=float(dd[i]),screenTowardBonePx=align,viewDepthDisplacementMm=float(dp@z),certain=bool(valid[i]),stockPixel=x['pixel'],adjacentBonePixel=x['bonePixel']))
archive=gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0);(R/'posterior-raw-source-targets1030.json.gz').write_bytes(archive)
q=dict(scope=__doc__,rawTopology=topo,guideCount=len(g),targetArchiveSHA=H(archive),positiveScreenTarget=int(sum(t['screenTowardBonePx']>0 for t in out)),canonicalProjectionMaxAbsMm=float(abs(d).max()),allRawOwnerFace=int(rawOwnerAll.sum()),sourceRawWeightQuantiles=Q(rw),rawSourceDistanceToScapulaMm=Q(ds),rawSourceBonePointStockSignedMm=Q(sd[valid]),rawSourceBonePointOldRejectedRawSignedMm=Q(dd[valid]),pairedConfident=int(valid.sum()),oldRejectedRawMoreThanStock=int((valid&(dd>sd+.5)).sum()),patchBoundsMm=[lo.tolist(),hi.tolist()],ownerPointsInPatch=int(ol.sum()),patchRows=rows,releaseReady=False)
(R/'posterior-raw-guide1030.json').write_text(json.dumps(q,indent=2));print(q)
