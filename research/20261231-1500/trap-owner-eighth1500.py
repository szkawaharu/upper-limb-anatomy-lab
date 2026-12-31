"""Owner-aware interpolation framework for the exact original upper-trap
research lattice across six measured anchors and current solver motion.
Decompose into harmonic rigid owner lift + smoothly interpolated free-node
residual. Linear/pchip residuals and uncorrected interpolation control.
Dense numerical samples are not continuous exact proof, clinical accuracy,
or release acceptance. Existing source owner identities unchanged."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,itertools,sys,time
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.interpolate import PchipInterpolator
D=Path('../grid1500');P=Path('../grid1400');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
# Reuse original exact barycentric and tetra graph definitions without
# requiring unrelated LAT source payload or executing that module.
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
rig=json.load(open(D/'rig-dense-eighth1500.json'));assert len(rig['anchorChecks'])==6 and len(rig['rows'])==1369
stock=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));angles=[0,30,60,90,135,171];poses={x['angle']:x['meta']['bones']for x in stock['poses']}
m=json.load(open(P/'trap/trap-compare-manifest.json'));X=np.fromfile(P/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);C=np.fromfile(P/'trap/trap-owner.u8','u1');assert H(X.tobytes())==m['sourceRestSHA']and H(C.tobytes())==m['classesSHA'];actual=X[C!=0];C0=C[C!=0]
prior=np.load(P/'trap-ambient-h24-p001-w0-boneguard-neighbor.npz');ray=np.load(P/'trap-ambient-h24-p001-w0-boneguard-neighbor-rayfit1430.npz');lo,n,h=prior['lo'],prior['n'],float(prior['step']);N=np.prod(n);node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;pa,pb=prior['pinTrunk'],prior['pinClavicle'];fixed=np.sort(np.r_[pa,pb]);free=np.setdiff1d(np.arange(len(node)),fixed);ia,ib=tetra_edges(n);K=graph(ia,ib,len(node));B=K[free][:,fixed];fac=splu((K[free][:,free]+diags(np.full(len(free),1e-7))).tocsc());j,w=weights(actual,lo,n,h)
def lift(b):
 r=b['clavicle'];rot=Rotation.from_quat(r['q']);a=node.copy();a[pb]=rot.apply(node[pb]-np.array(r['rest'])/S)+np.array(r['p'])/S
 a[free]+=fac.solve(-B@(a[fixed]-node[fixed]));return a
def exact_owner(Y,b):
 r=b['clavicle'];rot=Rotation.from_quat(r['q']);target=actual.copy();target[C0==2]=rot.apply(actual[C0==2]-np.array(r['rest'])/S)+np.array(r['p'])/S
 u=np.einsum('ij,ijk->ik',w,Y[j]);p=(u*S).astype('<f4');q=(target*S).astype('<f4');return int(np.any(p!=q,axis=1).sum()),float(np.max(np.linalg.norm(u-target,axis=1))),H(p.tobytes())
def simple_interp(knots,a):
 i=min(len(angles)-2,max(0,int(np.searchsorted(angles,a,side='right')-1)));u=(a-angles[i])/(angles[i+1]-angles[i]);return knots[i]*(1-u)+knots[i+1]*u
def quality(Y,b):
 A=J(Y,ia,ib,h);q=met(A);rr=Rotation.from_quat(b['clavicle']['q']).as_rotvec();T=Rotation.from_rotvec(.5*rr).as_matrix();V=T.T@A;ev=np.linalg.eigvalsh((V+V.transpose(0,2,1))*.5)[:,0];q.update(monoMin=float(ev.min()),monoBad=int((ev<.012).sum()))
 return q,T
ax=Rotation.from_quat(poses[135]['clavicle']['q']).as_rotvec();phase=lambda b:float(np.clip(Rotation.from_quat(b['clavicle']['q']).as_rotvec()@ax/(ax@ax),0,1));uu=np.array([phase(poses[a])for a in angles]);assert np.all(np.diff(uu[:5])>0) and abs(uu[4]-uu[5])<1e-12;phaseKnots=uu[:5];print('rotationPhaseAnchors',phaseKnots,'minimumPhaseStep',min(np.diff([phase(b['bones']) for b in rig['rows']])),flush=True)
rows=[];summary=[];worst={}
for highName,Z in [('neighbor',prior),('rayfit',ray)]:
 knots=[np.load(P/f'trap-sampled-{a}.npz')for a in angles[:4]]+[Z,Z]
 assert all(np.array_equal(k['lo'],lo)and np.array_equal(k['n'],n)and float(k['step'])==h and np.array_equal(k['pinTrunk'],pa)and np.array_equal(k['pinClavicle'],pb)for k in knots)
 fields=np.array([k['field']for k in knots]);lifts=[lift(poses[a])for a in angles];residual=fields[:,free]-np.array(lifts)[:,free];pchip=PchipInterpolator(angles,residual,axis=0);phasePchip=PchipInterpolator(phaseKnots,residual[:5],axis=0);err=[]
 for a,k,l in zip(angles,fields,lifts):
  v=l.copy();v[free]+=residual[angles.index(a)];err.append(float(np.max(np.abs(v-k))));assert err[-1]<1e-11
 for mode in ['harmonicPchip','phaseLinear','phasePchip']:
  vals=[];prev=None;prev2=None;maxStep=0.;maxAccel=0.;worstGate=None;worstScore=np.inf
  for x in rig['rows']:
   a=x['angle'];b=x['bones'];v=simple_interp(fields,a)if mode=='plainLinear'else lift(b)
   if mode=='harmonicLinear':v[free]+=simple_interp(residual,a)
   if mode=='harmonicPchip':v[free]+=pchip(a)
   if mode=='phaseLinear':
    u=phase(b);j0=min(3,max(0,int(np.searchsorted(phaseKnots,u,side='right')-1)));q=(u-phaseKnots[j0])/(phaseKnots[j0+1]-phaseKnots[j0]);v[free]+=(1-q)*residual[j0]+q*residual[j0+1]
   if mode=='phasePchip':v[free]+=phasePchip(phase(b))
   q,T0=quality(v,b);miss,err0,sha=exact_owner(v,b);q.update(angle=a,ownerF32Mismatches=miss,ownerMaxErrorMm=err0,ownerHash=sha)
   if prev is not None:maxStep=max(maxStep,float(np.max(np.linalg.norm(v-prev,axis=1))))
   if prev2 is not None:maxAccel=max(maxAccel,float(np.max(np.linalg.norm(v-2*prev+prev2,axis=1))))
   prev2=prev;prev=v.copy();vals.append(q)
   score=min(q['minSingular']-.5,2-q['maxSingular'],q['minDet']-.5,2-q['maxDet'],q['minPlaneArea']-.5,2-q['maxPlaneArea'],q['monoMin']-.012)
   if score<worstScore:worstScore=score;worstGate=(a,v.copy(),T0)
  d={'highAnchor':highName,'method':mode,'poses':len(vals),'shapeFailPoses':sum(bool(q['badTets']or q['monoBad'])for q in vals),'ownerMismatchPoses':sum(q['ownerF32Mismatches']>0 for q in vals),'maxOwnerMismatch':max(q['ownerF32Mismatches']for q in vals),'maxOwnerErrorMm':max(q['ownerMaxErrorMm']for q in vals),'minSingular':min(q['minSingular']for q in vals),'maxSingular':max(q['maxSingular']for q in vals),'minDet':min(q['minDet']for q in vals),'maxDet':max(q['maxDet']for q in vals),'minPlaneArea':min(q['minPlaneArea']for q in vals),'maxPlaneArea':max(q['maxPlaneArea']for q in vals),'minMono':min(q['monoMin']for q in vals),'worstGateMargin':worstScore,'worstAngle':worstGate[0],'maxEighthDegreeNodeStepMm':maxStep,'maxEighthDegreeSecondDifferenceMm':maxAccel,'maxAnchorReconstructionErrorMm':max(err),'releaseReady':False};summary.append(d);rows.append({'highAnchor':highName,'method':mode,'rows':vals});print(d,flush=True)
  if mode!='plainLinear':
   a,v,T0=worstGate;name=f'eighth-{highName}-{mode}-worst1500';f=D/(name+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=v,referenceRotation=T0,pinTrunk=pa,pinClavicle=pb);worst[name]={'angle':a,'fileSHA':H(f.read_bytes()),'fieldSHA':H(v.tobytes())}
out={'scope':__doc__,'sourceSHA':m['sourceRestSHA'],'ownerSHA':m['classesSHA'],'rigSHA':H((D/'rig-dense-eighth1500.json').read_bytes()),'angleAnchors':angles,'sourceAnchorFields':{'neighbor':H(prior['field'].tobytes()),'rayfit':H(ray['field'].tobytes())},'worstFields':worst,'summary':summary,'rows':rows,'seconds':time.time()-ts,'releaseReady':False}
(D/'trap-owner-eighth1500.json').write_text(json.dumps(out,separators=(',',':')))
