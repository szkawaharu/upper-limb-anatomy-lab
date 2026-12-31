"""Conservative scope screen for pre-existing open lower-trap sign
ambiguity. Freeze every support node of each ambiguous affected sample;
do not call the unresolved mesh closed, do not waive the release gate.
Test whether guide points retain free support. No geometry changed."""
from pathlib import Path
import json,numpy as np,hashlib,importlib.util
D=Path('../grid1400');G=Path('../grid0130');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
base='direct-broad-normal0000';z=np.load(D/(base+'.npz'));P=D/(base+'-parts');receipt=json.load(open(P/'receipt.json'));n=z['n'];h=float(z['step']);coord=np.indices(tuple(n)).reshape(3,-1).T
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
own=np.union1d(z['pinScapula'],z['pinHumerus']);fixed=np.union1d(own,np.setdiff1d(z['posteriorFrozenNodes'],z['locallyReleasedPosteriorNodes']));guide=json.load(open(G/'deltoid-gap-guide0130.json'));g=[x for x in guide['rows']if x['bone']=='scapula'];GX=np.array([x['source']for x in g]);gj,gw=weights(GX,z['lo'],n,h);near=np.zeros(len(coord),bool)
for i in np.unique(gj[gw>1e-12]):near|=(abs(coord-coord[i]).max(1)<=1)
active=np.setdiff1d(np.flatnonzero(near),fixed)
q=next(x for x in json.load(open(G/'deltoid-gap-neighbors0130.json'))['neighbors']if x['muscle']=='v59TrapLower');f=q['files']
def rd(key):r=f[key];b=Path(r['path']).read_bytes();assert H(b)==r['hash'];return np.frombuffer(b,r['dtype']).reshape(-1,3)
V=rd('positions').astype(float)/S;Fv=rd('faces');V0=rd('source').astype(float);F0=rd('source-faces')
if q['sourceUnits']=='atlas':V0=np.c_[-(V0[:,0]+14),1.7/S+V0[:,2]-1341,V0[:,1]+72+.08/S]
elif q['sourceUnits']=='world':V0/=S
else:assert q['sourceUnits']=='mm'
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
lock=[];rows=[]
for k in ['v60DeltMid','v60DeltPost']:
 t=next(x for x in receipt['rows']if x['id']==k)
 def rread(fn,typ,h):b=(P/f'{k}-{fn}.bin').read_bytes();assert H(b)==t[h];return np.frombuffer(b,typ).reshape(-1,3)
 X=rread('source-mm','<f8','sourceMmSHA');Y=rread('decoded','<f8','decodedSHA')/S;F=rread('faces','<u4','facesSHA');j,w=weights(X,z['lo'],n,h);moved=(np.isin(j,active)&(w>1e-12)).any(1);affected=np.flatnonzero(moved[F].any(1));ids=np.unique(F[affected]);E=np.unique(np.sort(F[affected][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda v:np.vstack([v[ids],v[F[affected]].mean(1),v[E].mean(1)]);XX,YY=sample(X),sample(Y);rad=np.sqrt(3)*.22+1e-6;sel=np.flatnonzero(((YY>=V.min(0)-rad)&(YY<=V.max(0)+rad)).all(1))
 if not len(sel):continue
 with nd.Mesh(V0,F0)as M:ds,_,_,fs,_=M.query(XX[sel],threads=4)
 with nd.Mesh(V,Fv)as M:dp,_,_,fp,_=M.query(YY[sel],threads=4)
 amb=((fs!=0)&(abs(ds)>1e-6))|((fp!=0)&(abs(dp)>1e-6));bad=sel[amb];jj,ww=weights(XX[bad],z['lo'],n,h);pin=np.unique(jj[ww>1e-12]);lock.extend(pin.tolist())
 rec=dict(muscle=k,allAffectedSamples=len(XX),nearLowerSamples=len(sel),sourceAmb=int(((fs!=0)&(abs(ds)>1e-6)).sum()),poseAmb=int(((fp!=0)&(abs(dp)>1e-6)).sum()),ambiguousUnion=len(bad),minAbsoluteSourceDistanceMm=float(abs(ds[amb]).min(initial=1e10)),minAbsolutePosedDistanceMm=float(abs(dp[amb]).min(initial=1e10)),supportNodes=len(pin),activeSupportNodes=int(np.isin(pin,active).sum()))
 rows.append(rec);print(rec,flush=True)
lock=np.unique(lock);remain=np.setdiff1d(active,lock);free=(gw*np.isin(gj,remain)).sum(1);out=dict(scope=__doc__,base=base,rows=rows,trueOwnerNodes=len(own),priorTemporaryLocks=len(fixed),originalActive=len(active),additionalAmbiguousSupportNodes=lock.tolist(),additionalActiveLocks=int(np.isin(lock,active).sum()),remainingActive=len(remain),guideCount=len(g),guideWithRemainingSupport=int((free>1e-12).sum()),medianRemainingGuideWeight=float(np.median(free)),releaseReady=False)
(G/'deltoid-gap-ambiguity-freeze0130.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k!='additionalAmbiguousSupportNodes'})
