"""Independent coupled deltoid broad source-fit candidate from measured
rigid screw/linear owner frames ONLY, not prior rejected raw H6 or local
fields. Additional soft targets are source-linked actual outer-contour
witnesses (stock is a visible comparator, not anatomical truth). No prior
temporary support considered anatomical. Exact material, full contact,
native appearance, continuous motion and physical-device checks are separate."""
from pathlib import Path
import os,sys,time,json,hashlib,gzip
sys.argv=[sys.argv[0],'6','0,0,0']
s=Path('research/20261231-2030/shared-midpost-chart2030.py').read_text()
exec(compile(s[:s.index('for wt in [0.,.01')].split("# Preserve posterior checked shape")[0], 'fresh-source-frames','exec'))
G=Path('../grid1100');tag='shared-contour-sourcefit1100';prior=np.load('research/20270101-0400/deltoid-humerus-clearance-b0400.npz');assert np.array_equal(lo,prior['lo'])and np.array_equal(n,prior['n']);assert np.array_equal(fixedGroups[0],prior['pinScapula'])and np.array_equal(fixedGroups[1],prior['pinHumerus'])
# No former frozen posterior nodes copied. True owner values derived solely
# from same measured bone rig. Prior shape loaded for reported comparison only.
p=Path('research/20270101-1100/posterior-native-contour-guides1100.json.gz');b=p.read_bytes();rr=json.load(open('research/20270101-1100/posterior-native-contour1100.json'));assert H(b)==rr['archiveSHA'];gg=json.loads(gzip.decompress(b));guides=[]
# Deduplicate across views: largest actual distance beyond old outline picks
# source bin. Keep both middle and posterior, cap weights per muscle.
for k in ['v60DeltMid','v60DeltPost']:
 g=[q for q in gg if q['muscle']==k];seen={}
 for q in g:
  key=tuple(np.floor(np.asarray(q['sourceMm'])/2).astype(int))
  if key not in seen or q['stockSilhouetteDistancePx']>seen[key]['stockSilhouetteDistancePx']:seen[key]=q
 guides.extend(seen.values())
GX=np.array([q['sourceMm']for q in guides]);GT=np.array([q['sameRawBaryStockMm']for q in guides]);gj,gw=weights(GX,lo,n,h);assert not np.any((np.isin(gj,fixed)&(gw>1e-12)).any(1));WG=coo_matrix((gw.ravel(),(np.repeat(np.arange(len(gj)),4),gj.ravel())),shape=(len(gj),N)).tocsr();gm=np.zeros(len(guides))
for k,m in [('v60DeltMid',350.),('v60DeltPost',700.)]:
 sel=np.array([q['muscle']==k for q in guides]);raw=np.minimum(35,np.array([q['stockSilhouetteDistancePx']for q in guides])[sel]);gm[sel]=m*raw/raw.sum()
LG=WG.T@diags(gm)@WG;rhsG=WG.T@(gm[:,None]*GT);rhs0=W.T@(massAll[:,None]*stockGuide);mu=1e-5
def measures(Y):
 r=assess(Y);d=WG@Y-GT;dist=np.linalg.norm(d,axis=1);r['contourTargetRMSMm']=float(np.sqrt(np.sum(gm*dist**2)/gm.sum()));r['contourTargetMedianMm']=float(np.median(dist));r['contourTargetMaxMm']=float(dist.max());return r
def score(Y):
 return float(np.sum(massAll[:,None]*(W@Y-stockGuide)**2)+np.sum(gm[:,None]*(WG@Y-GT)**2))
priorR=measures(prior['field']);rb=measures(ref);print('Fresh seed',rb,'prior failed visual comparator',priorR,'dedup guides',len(guides),flush=True)
best=ref.copy();bestQ=rb;bestScore=score(best);valid=good(bestQ);history=[];start=time.time();cap=float(os.environ.get('QA_SECONDS','300'))
for wt,iters in [(0.,100),(.04,140),(.12,160),(.30,180),(.8,180)]:
 LL=K0+wt*(L+LG)+diags(np.full(N,mu));fac=splu(LL[free][:,free].tocsc());fixedTerm=LL[free][:,fixed]@ownerRef[fixed];B0=wt*(rhs0+rhsG)+mu*ref;Y=best.copy();dual=np.zeros((len(ia),3,3))
 for it in range(1,iters+1):
  A0=J(Y,ia,ib,h);C=projM(A0+dual);tar=(C-dual).transpose(0,2,1).reshape(-1,3)*h;rhs=np.stack([np.bincount(bb,weights=tar[:,i],minlength=N)-np.bincount(aa,weights=tar[:,i],minlength=N)for i in range(3)],1)+B0;Y[free]=fac.solve(rhs[free]-fixedTerm);Y[fixed]=ownerRef[fixed];dual+=J(Y,ia,ib,h)-C
  if it%25==0 or it==1:
   q=measures(Y);sc=score(Y)
   if (good(q)and (not valid or sc<bestScore))or(not valid and q['badTets']+q['monoBad']<bestQ['badTets']+bestQ['monoBad']):best=Y.copy();bestQ=q;bestScore=sc;valid=good(q)
   elif valid and q['badTets']<len(ia)*.015:
    for alpha in [.1,.25,.5,.75]:
     u=best+alpha*(Y-best);u[fixed]=ownerRef[fixed];q0=measures(u);sc0=score(u)
     if good(q0)and sc0<bestScore:best=u.copy();bestQ=q0;bestScore=sc0
   history.append(dict(weight=wt,it=it,raw=q,best=bestQ,bestScore=bestScore));print('stage',wt,it,'raw',q['badTets'],q['monoBad'],'best',bestQ['badTets'],bestQ['monoBad'],'contourRMS',round(bestQ['contourTargetRMSMm'],3),'stockRMS',round(bestQ['stockRMSMm'],3),flush=True)
  if time.time()-start>cap:break
 if valid:
  assert np.array_equal(best[fixed],ownerRef[fixed]);np.savez_compressed(G/(tag+'.npz'),lo=lo,n=n,step=h,field=best,referenceRotation=T,pinScapula=fixedGroups[0],pinHumerus=fixedGroups[1],posteriorFrozenNodes=np.empty(0,int),locallyReleasedPosteriorNodes=np.empty(0,int))
 q=dict(scope=__doc__,tag=tag,guideCount=len(guides),guideSourceSHA=H(b),originalTrueOwnerNodes=len(fixed),copiedTemporarySupportNodes=0,initial=rb,priorFailedVisualComparison=priorR,best=bestQ,history=history,validNumericalMaterialOnly=valid,fieldSHA=H(best.tobytes())if valid else None,releaseReady=False);(G/(tag+'.json')).write_text(json.dumps(q,indent=2))
 if time.time()-start>cap:break
print('complete',valid,bestQ,flush=True)
