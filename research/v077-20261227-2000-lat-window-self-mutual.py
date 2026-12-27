"""Sampled relative lat self and actual same-body inter-muscle contacts.
Same-source stock and candidate at p90 80.5–82.5; 9 key poses first,
65 if all key samples pass. Center compares 16 actual stock/refined muscles.
VTK+SAT nonadjacent contacts; not continuous, local material-volume or clinical proof."""
from pathlib import Path as P
import numpy as np,json,hashlib,struct,subprocess,sys,types,vtk
W=P('recovery1227-2000/work');D=P('recovery1227-1800/work/dynamic-p90-lat-state1800');H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();s=.00555
rec=json.load((D/'lat-state.json').open());F=np.fromfile(D/rec['files']['faces']['name'],'<u4').reshape(-1,3).astype(int)
man=json.load((W/'2000-lat-stock-near815-samples.json').open());cr=json.load((W/'2000-lat-sampled-window-bone-result.json').open());assert cr['allSampledNonworsening'];stock={r['angle']:r for r in man['rows']};cand=cr['poseAssets']
src2=P('recovery2230/work/chest_cross_disjoint2230.py').read_text();exec(compile(src2[src2.index("mod=P("):src2.index('def envelope')]+src2[src2.index('def broad'):src2.index('def check')],'old independent SAT and broad','exec'))
def arr(x,t,shape):
 p=W/x['file'];assert H(p)==x['sha'];return np.fromfile(p,t).reshape(shape).astype(float)/s
def hits(A,B,Fa,Fb,cf,selfpair=False):
 ij=broad(A,A,B,B,Fa[cf],Fb,np.zeros(len(A)),np.zeros(len(B)));ij[:,0]=cf[ij[:,0]]
 if selfpair:
  ij=np.unique(np.sort(ij,axis=1),axis=0);same=(Fa[ij[:,0],:,None]==Fb[ij[:,1],None,:]).any((1,2));ij=ij[~same]
 hit=set();unc=set()
 for k in range(0,len(ij),4096):
  z=ij[k:k+4096];a=A[Fa[z[:,0]]];b=B[Fb[z[:,1]]];bad,_=cert(a,a,b,b,max_depth=0)
  for i in bad:
   pair=tuple(map(int,z[i]));(hit if vtk.vtkTriangle.TrianglesIntersect(*a[i].tolist(),*b[i].tolist())else unc).add(pair)
 return hit,unc,len(ij)
out=dict(scope=__doc__,sourceWindowDeltaSHA=cr['candidateDeltaSHA'],selfRows=[],mutualRows=[],releaseReady=False)
def save():(W/'2000-lat-window-self-mutual-result.json').write_text(json.dumps(out,indent=2))
def selfat(e):
 Q=arr(stock[e],'<f4',(-1,3));Y=arr(cand[str(e)],'<f4',(-1,3));cf=np.flatnonzero((Y!=Q).any(1)[F].any(1))
 if not len(cf):return dict(angle=e,affectedFaces=0,newHits=0,newUnresolved=0,baselineHits=0,candidateHits=0)
 rb,ub,nb=hits(Q,Q,F,F,cf,True);rc,uc,nc=hits(Y,Y,F,F,cf,True)
 return dict(angle=e,affectedFaces=len(cf),baselineHits=len(rb),candidateHits=len(rc),newHits=len(rc-rb),removedHits=len(rb-rc),newUnresolved=len(uc-ub),baselineUnresolved=len(ub),candidateUnresolved=len(uc),broad=[nb,nc],newPairs=sorted(rc-rb),newUnresolvedPairs=sorted(uc-ub))
keys=[80.5,80.75,81,81.25,81.5,81.75,82,82.25,82.5]
for e in keys:
 r=selfat(e);out['selfRows'].append(r);save();print('self',e,r['newHits'],r['newUnresolved'],r['affectedFaces'],flush=True)
if all(not(r['newHits'] or r['newUnresolved'])for r in out['selfRows']):
 for e in sorted(float(x)for x in cand if float(x)not in keys):
  r=selfat(e);out['selfRows'].append(r);save();print('self',e,r['newHits'],r['newUnresolved'],r['affectedFaces'],flush=True)
  if r['newHits'] or r['newUnresolved']:break
out['all65SelfSampledNoNew']=len(out['selfRows'])==65 and all(not(r['newHits']or r['newUnresolved'])for r in out['selfRows'])
M=P('user-review-1222/2300/v7-code-fixture/dist');A=W/'dynamic-stock-minimal2000';rr=json.load((A/'receipt.json').open());assert rr['allChecks']and rr['latExact'];old=P('recovery1227-1930/work/dynamic-p90-raw-lat1930');r=json.load((old/'receipt.json').open());row=next(x for x in r['rows']if x['angle']==81.5 and x['yaw']==270 and x['latMode']=='stock');z=json.load((M/'ac-1630-p90-lev815/manifest.json').open());ref={}
for id,k in [('v59TrapUpper','trap'),('v60DeltMid','mid'),('v60DeltPost','post'),('v58Levator','lev')]:
 p=old/row['positions'][k]['name'];assert H(p)==row['positions'][k]['SHA'];f=M/z['charts'][k]['faces']['file'];assert H(f)==z['charts'][k]['faces']['sha'];q=np.fromfile(p,'<f4').reshape(-1,3).astype(float)/s;g=np.fromfile(f,'<u2').reshape(-1,3).astype(int);assert len(q)==z['charts'][k]['vertices'];ref[id]=(q,g)
Q=arr(stock[81.5],'<f4',(-1,3));Y=arr(cand['81.5'],'<f4',(-1,3));cf=np.flatnonzero((Y!=Q).any(1)[F].any(1))
for x in rr['exports']:
 id=x['id']
 if id=='v59Lat':continue
 if id in ref:P0,G=ref[id]
 else:
  p=A/x['files']['positions']['name'];g=A/x['files']['faces']['name'];assert H(p)==x['files']['positions']['SHA']and H(g)==x['files']['faces']['SHA'];P0=np.fromfile(p,'<f4').reshape(-1,3).astype(float)/s;G=np.fromfile(g,'<u4').reshape(-1,3).astype(int)
 rb,ub,nb=hits(Q,P0,F,G,cf);rc,uc,nc=hits(Y,P0,F,G,cf);r=dict(id=id,refined=id in ref,baselineHits=len(rb),candidateHits=len(rc),newHits=len(rc-rb),removedHits=len(rb-rc),newUnresolved=len(uc-ub),baselineUnresolved=len(ub),candidateUnresolved=len(uc),broad=[nb,nc],newPairs=sorted(rc-rb),newUnresolvedPairs=sorted(uc-ub));out['mutualRows'].append(r);print('mutual',id,r['newHits'],r['newUnresolved'],r['baselineHits'],r['candidateHits'],flush=True);save()
out['centralMutualNoNew']=len(out['mutualRows'])==16 and all(not(r['newHits']or r['newUnresolved'])for r in out['mutualRows']);save();print('COMPLETE',out['all65SelfSampledNoNew'],out['centralMutualNoNew'],flush=True)
