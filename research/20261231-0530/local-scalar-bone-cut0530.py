"""Local common scalar screw chart with sampled signed depth constraints.
Same source vertex/edge/face identity; unchanged owner and soft target floors.
Four pose shape and determinant constraints, 135-degree all nearby bones and
upper trap signed depth guard. Previous candidate is rejected, so progress
is a partial research comparison, not a pass."""
from pathlib import Path
import numpy as np,json,sys,hashlib,re,gzip,vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy,vtk_to_numpy
src=Path('work0530/local-scalar0530.py').read_text();exec(compile(src[:src.index('baseq,_=assess(zero)')],'local-scalar','exec'))
tag=tag+'-bone-cut';baseq,_=assess(zero);print('base',baseq,flush=True)
# All affected vertices, edges and face centroids, identity preserved.
sid=np.concatenate([np.repeat(active[:,None],3,1),np.c_[EE,EE[:,0]],FF]);sb=np.concatenate([np.tile([1.,0.,0.],(len(active),1)),np.tile([.5,.5,0.],(len(EE),1)),np.full((len(FF),3),1/3)])
sample=lambda V:np.sum(V[sid]*sb[:,:,None],1)
x0=sample(X);y0=sample(ref[135][0]);print('sample count',len(sid),flush=True)
rig0=json.load(gzip.open('work0330/repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));rig=next(x['bones']for x in rig0['stockFrames']if x['angle']==135 and x['yaw']==315);ident={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
D=Path('work0330');html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);verified={z['id']:z for z in atlas['verified']};bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({z['id']:z['file']for z in man});assert len(bones)==82
def poly(V,F):
 b=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(V,deep=True));b.SetPoints(pt);cells=vtk.vtkCellArray();co=np.c_[np.full(len(F),3),F].astype(np.int64).ravel()
 from vtk.util.numpy_support import numpy_to_vtkIdTypeArray
 cells.SetCells(len(F),numpy_to_vtkIdTypeArray(co,deep=True));b.SetPolys(cells);return b
def dist(b):
 ed=vtk.vtkFeatureEdges();ed.SetInputData(b);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();assert ed.GetOutput().GetNumberOfCells()==0;d=vtk.vtkImplicitPolyDataDistance();d.SetInput(b);return d
fixed=[]
def addguard(name,b,src,rot,off,rest):
 v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);lo=v.min(0);hi=v.max(0);z=rot.inv().apply(y0-off)+rest;sel=np.flatnonzero(((z>=lo-12)&(z<=hi+12)).all(1))
 if not len(sel):return
 di=dist(b);sd=dist(src)if src is not b else di;source=np.array([sd.EvaluateFunction(v)for v in x0[sel]]);dep=np.array([di.EvaluateFunction(v)for v in z[sel]]);absallow=np.maximum(-source,0)+.1;allow=np.maximum(absallow,-dep)
 fixed.append((name,di,rot,off,rest,sel,allow,absallow,dep));print('guard',name,len(sel),'bad',int((dep+absallow<0).sum()),flush=True)
for name,fn in bones.items():
 p=Path('/tmp/atlas0530')/fn;assert hashlib.sha256(p.read_bytes()).hexdigest()==verified[fn[:-4]]['sha256'];sr=vtk.vtkSTLReader();sr.SetFileName(str(p));sr.Update();b=sr.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];b.GetPoints().SetData(numpy_to_vtk(v,deep=True));b.Modified();q=rig.get(name,ident);rot=Rotation.from_quat(q['q']);off=np.array(q['p'])/S;rest=np.array(q['rest'])/S;addguard(name,b,b,rot,off,rest)
A=D/'payload';f=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);x=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);y=np.fromfile(D/'results/ribcurl-cut-12-4-135.f32','<f4').reshape(-1,3).astype(float)/S;addguard('upperTrapClosed',poly(y,f),poly(x,f),Rotation.identity(),np.zeros(3),np.zeros(3))
def bonemetrics(Y,dy=None):
 pts=sample(Y);m=[];ab=[];jj=[];ns=[]
 for name,di,rot,off,rest,sel,allow,absallow,dep in fixed:
  z=rot.inv().apply(pts[sel]-off)+rest;d=np.array([di.EvaluateFunction(v)for v in z]);m.append(d+allow);ab.append(d+absallow);ns.append((name,len(sel)))
  if dy is not None:
   g=[]
   for v in z:
    a=[0.,0.,0.];di.EvaluateGradient(v,a);g.append(a)
   g=rot.apply(np.array(g));idx=sid[sel];G=np.sum(g[:,None,:]*dy[idx],2)*sb[sel];J=sum(B[idx[:,i]].multiply(G[:,i,None])for i in range(3));jj.append(J.tocsr())
 return np.concatenate(m),np.concatenate(ab),vstack(jj,format='csr')if dy is not None else None,ns,float(N(pts-y0).max(initial=0))
bm0,ab0,_,ns0,_=bonemetrics(ref[135][0]);target=np.concatenate([np.full(l,k=='R7',bool)for k,l in ns0]);print('target all',int(target.sum()),'bad',int((ab0[target]<0).sum()),'loss',float(np.maximum(-ab0[target],0).sum()),flush=True)
def bsummary(bm,ab,ns,delta):
 out={};i=0
 for name,l in ns:
  p=bm[i:i+l];q=ab[i:i+l];old=ab0[i:i+l];i+=l
  out[name]={'guard':int((p<-1e-5).sum()),'newBadVsChart':int(((old>=0)&(q<0)).sum()),'bad':int((q<0).sum()),'loss':float(np.maximum(-q,0).sum()),'worstExtraMm':float(.1-q.min(initial=.1))}
 return {'boneGuard':int((bm<-1e-5).sum()),'boneNewBad':int(((ab0>=0)&(ab<0)).sum()),'targetLoss':float(np.maximum(-ab[target],0).sum()),'targetBad':int((ab[target]<0).sum()),'maxSampleMoveMm':delta,'boneRows':out}
b0=bsummary(bm0,ab0,ns0,0);print('BONE BASE',b0,flush=True)
# Target signed depth rather than point interval, retaining baseline depths and no
# worsening of any near-bound non-target contact. Guard all changed shape faces.
previous=json.load(open(O/'local-scalar-12_6-3-guard-bone.json'));assert np.array_equal(C,np.array(previous['centersMm'])) and np.array_equal(rad,np.array(previous['radiiMm']));c=np.array(previous['coefs']);q,rr=assess(c);bm,ab,_,ns,delta=bonemetrics(rr[135][0]);q.update(bsummary(bm,ab,ns,delta));assert q['boneGuard']==0 and q['boneNewBad']==0 and q['shapeDetGuard']==0;best=q;hist=[];cuts=set();K=len(c);print('START PREVIOUS',q['targetBad'],q['targetLoss'],flush=True);I=eye(K,format='csr');empty=lambda n,m:csr_matrix((n,m));stale=0
for it in range(8):
 raw,t,ev=evaluate(c,True);_,fac=smoothclip(raw);Y,V=pos(t,135);bm,ab,Jb,ns,delta=bonemetrics(ev[135][0],V*fac[:,None]);trust=.025 if it<4 else .035
 hardm=[pmat];hardrhs=[prhs-pmat@c]
 for a,(Y,rat,de,J,Jd) in ev.items():
  d=de[active];j=Jd[active].tocsr();rd=np.asarray(abs(j).sum(1)).ravel();l=np.minimum(np.maximum(d-.5,0),.001);h=np.minimum(np.maximum(2-d,0),.001);ml=(rd>0)&(d-.5<rd*trust+.001);mh=(rd>0)&(2-d<rd*trust+.001);hardm.extend([-j[ml],j[mh]]);hardrhs.extend([d[ml]-.5-l[ml],2-d[mh]-h[mh]])
  L,U=lims[a];rr=np.asarray(abs(J).sum(1)).ravel();ml=(rr>0)&(rat-L<rr*trust+.002);mh=(rr>0)&(U-rat<rr*trust+.002);l=np.minimum(np.maximum(rat-L,0),.00025);h=np.minimum(np.maximum(U-rat,0),.00025);hardm.extend([-J[ml],J[mh]]);hardrhs.extend([np.maximum(rat[ml]-L[ml]-l[ml],0),np.maximum(U[mh]-rat[mh]-h[mh],0)])
 br=np.asarray(abs(Jb).sum(1)).ravel();bh=(br>0)&(bm<br*trust+.015);reserve=np.minimum(np.maximum(bm,0),.006)
 # if previously exactly at permitted depth but not bad, use small reserve on
 # already-safe positive distances; a hard actual line-search prevents new bad.
 if cuts:
  ci=np.array(sorted(cuts),int);ci=ci[br[ci]>0];bh[ci]=True;reserve[ci]=np.maximum(reserve[ci],.003)
 hardm.append(-Jb[bh]);hardrhs.append(bm[bh]-reserve[bh])
 softrows=np.flatnonzero(target&(ab<.025)&(br>0));nT=len(softrows);IT=eye(nT,format='csr');M=vstack(hardm,format='csr');rhs=np.concatenate(hardrhs)
 mat=vstack([hstack([M,empty(M.shape[0],K+nT)]),hstack([-Jb[softrows],empty(nT,K),-IT]),hstack([I,-I,empty(K,nT)]),hstack([-I,-I,empty(K,nT)])],format='csr');bb=np.r_[rhs,ab[softrows]-.02,np.zeros(2*K)];obj=np.r_[np.zeros(K),np.full(K,.4),np.full(nT,1.)]
 print('LP',it,'shape/bone rows',M.shape[0],'soft',nT,'nnz',mat.nnz,flush=True);sol=linprog(obj,A_ub=mat,b_ub=bb,bounds=[(-trust,trust)]*K+[(0,None)]*(K+nT),method='highs-ipm',options={'time_limit':45})
 if not sol.success:print('LP fail',sol.message,flush=True);break
 got=False
 for step in (1.,.5,.25,.125,.0625,.03125,.015625):
  d=c+step*sol.x[:K];q,r=assess(d)
  if q['pinError'] or q['softError']>1e-9 or q['shapeDetGuard']:
   print('reject geometry',it,step,q['shapeDetGuard'],flush=True);continue
  bm1,ab1,_,nn,delta=bonemetrics(r[135][0]);bo=bsummary(bm1,ab1,nn,delta);q.update(bo)
  print('trial',it,step,'bone guard',bo['boneGuard'],'new',bo['boneNewBad'],'loss',round(bo['targetLoss'],4),'bad',bo['targetBad'],flush=True)
  if bo['boneGuard'] or bo['boneNewBad'] or delta>10 or bo['targetLoss']>=best['targetLoss']-1e-5:
   if step>=.125:cuts.update(map(int,np.flatnonzero((bm1<-1e-5)|((ab0>=0)&(ab1<0)))))
   continue
  c=d;best=q;hist.append({'iteration':it,'step':step,**q});print('ACCEPT',it,step,'targetBad',q['targetBad'],'loss',q['targetLoss'],flush=True);got=True;break
 if not got:
  stale+=1
  print('retry cuts',len(cuts),flush=True)
  if stale>=3:break
 else:stale=0
 if best['targetLoss']<.01:break
q,r=assess(c);bm,ab,_,ns,delta=bonemetrics(r[135][0]);q.update(bsummary(bm,ab,ns,delta));report={'scope':__doc__,'tag':tag,'radiusMm':radii,'spacingMm':spacing,'centersMm':C.tolist(),'radiiMm':rad.tolist(),'coefs':c.tolist(),'baseline':{**baseq,**b0},'history':hist,'final':q,'releaseReady':False}
out=[]
for a,(Y,rat,det)in r.items():
 loss,ro=calc(Y,det,a,tag);out.append({'angle':a,'loss':loss,'shapeBad':sum(v['edgeBad']+v['areaBad']for v in ro),'nearStationary':sum(v['nearStationary']for v in ro),'rows':ro})
report['allGeometry']=out;(O/(tag+'.json')).write_text(json.dumps(report,indent=2));print('FINAL',tag,q['targetBad'],q['targetLoss'],[(x['angle'],x['shapeBad'],x['nearStationary'])for x in out],flush=True)
