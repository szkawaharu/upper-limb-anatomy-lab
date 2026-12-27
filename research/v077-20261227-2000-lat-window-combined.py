"""Conservative one-window eventlock across all sampled shape/bone, self
and central 16 neighboring muscles. Keeps existing exact original fixed
coordinates and rest source. Not a continuous or complete mutual proof."""
from pathlib import Path as P
import numpy as np,json,hashlib,struct,subprocess,sys,types,vtk
W=P('recovery1227-2000/work');code=(W/'lat_window_bone2000.py').read_text();exec(compile(code[:code.index('history=[]')],'existing exact sampled shape bone constraints','exec'))
old=J(W/'2000-lat-sampled-window-bone-result.json');assert old['allSampledNonworsening'];delta=arr(W/'2000-lat-window-bone-delta.f64',old['candidateDeltaSHA'],'<f8',(-1,3)).copy()/s
src2=P('recovery2230/work/chest_cross_disjoint2230.py').read_text();exec(compile(src2[src2.index("mod=P("):src2.index('def envelope')]+src2[src2.index('def broad'):src2.index('def check')],'old independent SAT and broad','exec'))
def hits(A,B,Fa,Fb,cf,selfpair=False):
 ij=broad(A,A,B,B,Fa[cf],Fb,np.zeros(len(A)),np.zeros(len(B)));ij[:,0]=cf[ij[:,0]]
 if selfpair:
  ij=np.unique(np.sort(ij,axis=1),axis=0);same=(Fa[ij[:,0],:,None]==Fb[ij[:,1],None,:]).any((1,2));ij=ij[~same]
 hit=set();unc=set()
 for k in range(0,len(ij),4096):
  z=ij[k:k+4096];a=A[Fa[z[:,0]]];b=B[Fb[z[:,1]]];bad,_=cert(a,a,b,b,max_depth=0)
  for j in bad:
   pair=tuple(map(int,z[j]));(hit if vtk.vtkTriangle.TrianglesIntersect(*a[j].tolist(),*b[j].tolist())else unc).add(pair)
 return hit,unc,len(ij)
def selfat(e):
 Q=stock[e][0];Y=((Q+bump(e)*delta)*s).astype('<f4').astype(float)/s;cf=np.flatnonzero((Y!=Q).any(1)[F].any(1))
 if not len(cf):return dict(angle=e,affectedFaces=0,newHits=0,newUnresolved=0),np.empty(0,int)
 rb,ub,nb=hits(Q,Q,F,F,cf,True);rc,uc,nc=hits(Y,Y,F,F,cf,True);new=rc-rb;u=uc-ub
 lock=np.unique(F[np.unique(np.array(list(new|u),int))])if new or u else np.empty(0,int)
 return dict(angle=e,affectedFaces=len(cf),baselineHits=len(rb),candidateHits=len(rc),newHits=len(new),removedHits=len(rb-rc),newUnresolved=len(u),newPairs=sorted(new),newUnresolvedPairs=sorted(u)),lock
M=P('user-review-1222/2300/v7-code-fixture/dist');A=W/'dynamic-stock-minimal2000';rr=J(A/'receipt.json');prev=P('recovery1227-1930/work/dynamic-p90-raw-lat1930');r=J(prev/'receipt.json');row=next(x for x in r['rows']if x['angle']==81.5 and x['yaw']==270 and x['latMode']=='stock');z=J(M/'ac-1630-p90-lev815/manifest.json');ref={}
for id,k in [('v59TrapUpper','trap'),('v60DeltMid','mid'),('v60DeltPost','post'),('v58Levator','lev')]:
 p=prev/row['positions'][k]['name'];assert H(p)==row['positions'][k]['SHA'];f=M/z['charts'][k]['faces']['file'];assert H(f)==z['charts'][k]['faces']['sha'];q=np.fromfile(p,'<f4').reshape(-1,3).astype(float)/s;g=np.fromfile(f,'<u2').reshape(-1,3).astype(int);assert len(q)==z['charts'][k]['vertices'];ref[id]=(q,g)
oth={}
for x in rr['exports']:
 id=x['id']
 if id=='v59Lat':continue
 if id in ref:oth[id]=ref[id]
 else:
  p=A/x['files']['positions']['name'];g=A/x['files']['faces']['name'];assert H(p)==x['files']['positions']['SHA']and H(g)==x['files']['faces']['SHA'];oth[id]=(np.fromfile(p,'<f4').reshape(-1,3).astype(float)/s,np.fromfile(g,'<u4').reshape(-1,3).astype(int))
Q=stock[81.5][0]
def mutual():
 Y=((Q+delta)*s).astype('<f4').astype(float)/s;cf=np.flatnonzero((Y!=Q).any(1)[F].any(1));rows=[];locks=[]
 for id,(p,g) in oth.items():
  if not len(cf):continue
  rb,ub,nb=hits(Q,p,F,g,cf);rc,uc,nc=hits(Y,p,F,g,cf);new=rc-rb;u=uc-ub;rows.append(dict(id=id,refined=id in ref,baselineHits=len(rb),candidateHits=len(rc),newHits=len(new),removedHits=len(rb-rc),newUnresolved=len(u),newPairs=sorted(new),newUnresolvedPairs=sorted(u)))
  if new or u:locks.append(np.unique(F[np.array(sorted({i for i,j in new|u}),int)]))
 return rows,locks
initial=J(W/'2000-lat-window-self-mutual-result.json');locks=[]
for r in initial['selfRows']:
 pairs=r.get('newPairs',[])+r.get('newUnresolvedPairs',[])
 if pairs:locks.append(np.unique(F[np.unique(np.array(pairs,int))]))
for r in initial['mutualRows']:
 pairs=r.get('newPairs',[])+r.get('newUnresolvedPairs',[])
 if pairs:locks.append(np.unique(F[np.array(sorted({i for i,j in pairs}),int)]))
ix=np.unique(np.concatenate(locks));print('initial cross lock',len(ix),flush=True);delta[ix]=0
history=[];last={}
for outer in range(6):
 for it in range(9):
  rows=[];locks=[]
  for e in sorted(stock):
   y,l,r=checked(e,delta);rows.append(r);locks.append(l)
  ix=np.unique(np.concatenate(locks));ix=ix[(delta[ix]!=0).any(1)];print('shape/bone',outer,it,len(ix),sum(r['badArea']+r['badEdge']+r['boneBad']for r in rows),flush=True)
  if not len(ix):break
  delta[ix]=0
 keys=[80.5,80.75,81,81.25,81.5,81.75,82,82.25,82.5];selfRows=[];locks=[]
 for e in keys:
  r,l=selfat(e);selfRows.append(r);locks.append(l)
 if not any(r['newHits']or r['newUnresolved']for r in selfRows):
  for e in sorted(x for x in stock if x not in keys):
   r,l=selfat(e);selfRows.append(r);locks.append(l)
 mrows,ml=mutual();locks+=ml
 ix=np.unique(np.concatenate(locks));ix=ix[(delta[ix]!=0).any(1)] if len(ix) else ix
 last=dict(round=outer,retained=int((delta!=0).any(1).sum()),center=next(r for r in rows if r['angle']==81.5),sampledShapeBoneAll=all(not(r['badArea']or r['badEdge']or r['boneBad'])for r in rows),selfRows=selfRows,mutualRows=mrows,selfAll65=len(selfRows)==65 and all(not(r['newHits']or r['newUnresolved'])for r in selfRows),centralMutualAll=len(mrows)==16 and all(not(r['newHits']or r['newUnresolved'])for r in mrows),lockCount=len(ix))
 history.append(last);(W/'2000-lat-window-combined-progress.json').write_text(json.dumps(dict(scope=__doc__,rounds=history,releaseReady=False),indent=2));print('ROUND',outer,last['retained'],len(selfRows),sum(r['newHits']+r['newUnresolved']for r in selfRows),sum(r['newHits']+r['newUnresolved']for r in mrows),len(ix),flush=True)
 if not len(ix):break
 delta[ix]=0
# A final exact shape/bone readback and candidate assets only if final round complete; if
# still unresolved retain last diagnostic result, not claim newly frozen state tested.
if last and last['lockCount']==0:
 rows=[];assets={}
 for e in sorted(stock):
  y,l,r=checked(e,delta);rows.append(r);b=(y*s).astype('<f4').tobytes();fn=f'2000-lat-window-combined-{e}.f32';(W/fn).write_bytes(b);assets[str(e)]={'file':fn,'sha':hashlib.sha256(b).hexdigest()}
 b=(delta*s).astype('<f8').tobytes();(W/'2000-lat-window-combined-delta.f64').write_bytes(b);out=dict(scope=__doc__,history=history,allShapeBone=all(not(r['badArea']or r['badEdge']or r['boneBad'])for r in rows),all65Self=last['selfAll65'],centralMutual=last['centralMutualAll'],center=next(r for r in rows if r['angle']==81.5),testedBones=list(bones),assets=assets,deltaSHA=hashlib.sha256(b).hexdigest(),releaseReady=False);(W/'2000-lat-window-combined-result.json').write_text(json.dumps(out,indent=2));print('COMPLETE',out['allShapeBone'],out['all65Self'],out['centralMutual'],flush=True)
else:print('INCOMPLETE',flush=True)
