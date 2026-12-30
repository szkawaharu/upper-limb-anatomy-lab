"""Research-only local common scalar-weight chart on original source mesh.
Compact C2 Wendland bumps; fixed owner and soft source-near motion retained.
LP uses source vertex weights, exact SE(3) screw velocity and discrete edge /
face ratio Jacobians at four verified rig poses. Guarded nonlinear line
search checks shape and sampled determinant; pointwise R7 clearance interval
only. This is not an adopted geometry or a continuous tissue certificate."""
from pathlib import Path
import numpy as np,json,sys,itertools
from scipy.optimize import linprog,brentq
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix,coo_matrix,eye,hstack,vstack
src=Path('work0500/scap-common-chart0500.py').read_text();exec(compile(src[:src.index('fits=[];rows=[]')],'common-chart','exec'))
old=O;O=Path('work0530/results');O.mkdir(exist_ok=True,parents=True)
orb=json.load(open(old/'chart-orbit-feasibility0500.json'));rows=orb['rows'];ids=np.array([r['id']for r in rows])+regions[2].start
base=json.load(open(old/'chartbest0500.json'))['selected'];terms=np.array(base['terms']);A,G=evalmat(z,terms);c0=np.array(base['params']);p0=A@c0;g0=np.stack([g@c0 for g in G],1)
radii=[float(v) for v in sys.argv[1].split(',')];spacing=float(sys.argv[2]);mode=sys.argv[3];tag='contact-interior-scalar-'+sys.argv[1].replace(',','_')+'-'+sys.argv[2]+'-'+mode
# centers at representative original source vertices with additional grid coverage.
Q=X[ids];cell=np.floor(Q/spacing).astype(int);_,inv=np.unique(cell,axis=0,return_inverse=True);centers=[]
for i in range(inv.max()+1):
 p=Q[inv==i];centers.append(p[np.argmin(N(p-p.mean(0)))])
centers=np.array(centers);CR=[(c,r)for r in radii for c in centers];C=np.array([q[0]for q in CR]);rad=np.array([q[1]for q in CR]);K=len(C);tree=cKDTree(X);rr=[];cc=[];vv=[];gg=[[],[],[]]
for j,(c,r)in enumerate(CR):
 ix=np.array(tree.query_ball_point(c,r),int);d=X[ix]-c;q=N(d)/r;m=q<1;ix=ix[m];d=d[m];q=q[m];rr.extend(ix);cc.extend([j]*len(ix));vv.extend((1-q)**4*(1+4*q));g=-20*(1-q[:,None])**3*d/r**2
 for a in range(3):gg[a].extend(g[:,a])
B=csr_matrix((vv,(rr,cc)),shape=(len(X),K));BG=[csr_matrix((v,(rr,cc)),shape=B.shape)for v in gg];active=np.flatnonzero(np.asarray(B.getnnz(1))>0);print('basis',K,'active',len(active),'pins',int(pin[active].sum()),'soft',len(np.intersect1d(active,soft)),flush=True)
def unclip(v,lower):
 if v==0:return -np.inf if lower else 0.
 if v==1:return 1. if lower else np.inf
 if v<.015:return brentq(lambda u:.015*(6*u**3-8*u**4+3*u**5)-v,0,1)*.015
 if v>.985:return 1-unclip(1-v,not lower)
 return v
lo=[];hi=[]
for r in rows:
 w0=r['nearestSampledClearWeight'];s=next(q for q in r['sampledClearWeightSegments']if q[0]-1e-9<=w0<=q[1]+1e-9);lo.append(unclip(s[0],True));hi.append(unclip(s[1],False))
lo=np.array(lo);hi=np.array(hi);tids=ids
# exact original vertex constraints and motion floor in true clipped weight
ap=active[pin[active]];asf=np.intersect1d(active,soft);low=np.array([unclip(.5*w[i],True)for i in asf]);pinm=np.r_[ap[w[ap]==0],ap[w[ap]==1],asf];pmat=vstack([B[ap[w[ap]==0]],-B[ap[w[ap]==1]],-B[asf]],format='csr');prhs=np.r_[-p0[ap[w[ap]==0]],p0[ap[w[ap]==1]]-1,p0[asf]-low]
# global edge and face IDs, affected subset.
E=np.concatenate([e+s.start for e,s in zip(es,regions)]);F=np.concatenate([f+s.start for f,s in zip(fs,regions)]);LE=np.concatenate(ls);AR=np.concatenate(ars);am=np.zeros(len(X),bool);am[active]=True;ei=np.flatnonzero(am[E].any(1));fi=np.flatnonzero(am[F].any(1));EE=E[ei];FF=F[fi];le=LE[ei];ar0=AR[fi]
# actual rigid screw velocity for each angle gives det exactly by rank-one update.
poses={}
for angle,b in rigs.items():
 q=Rotation.from_quat(b['q']);r0=np.array(b['rest'])/S;p=np.array(b['p'])/S;om=q.as_rotvec();d=p-r0;theta=N(om);T=np.array([[0,-om[2],om[1]],[om[2],0,-om[0]],[-om[1],om[0],0.]]);T2=T@T;V=np.eye(3)+(1-np.cos(theta))/theta**2*T+(theta-np.sin(theta))/theta**3*T2;vel=np.linalg.solve(V,d);u=np.cross(om,X-r0)+vel
 # derivative raw with respect to local coefficients
 Dm=sum(BG[j].multiply(u[:,j,None])for j in range(3)).tocsr()
 poses[angle]=(r0,om,theta,T,T2,vel,u,Dm)
def field(c):
 raw=p0+B@c;t,fac=smoothclip(raw);grad=g0+np.stack([b@c for b in BG],1);return raw,t,fac,grad
def pos(t,a):
 r0,om,theta,T,T2,vel,u,Dm=poses[a];q=Rotation.from_rotvec(t[:,None]*om);ta=t[:,None,None];tv=(ta*np.eye(3)+(1-np.cos(theta*ta))/theta**2*T+(theta*ta-np.sin(theta*ta))/theta**3*T2)@vel;Y=q.apply(X-r0)+r0+tv;return Y,np.cross(om,Y-r0)+vel
def shape(Y,dY=None):
 d=Y[EE[:,1]]-Y[EE[:,0]];l=N(d);er=l/le;p=Y[FF];u=p[:,1]-p[:,0];v=p[:,2]-p[:,0];cr=np.cross(u,v);ar=N(cr);rat=ar/ar0
 if dY is None:return np.r_[er,rat]
 # derivative per vertex scalar weight, composed with B. 
 ed=d/l[:,None]/le[:,None];eg=np.stack([-ed,ed],1);nn=cr/ar[:,None];b=np.cross(v,nn)/ar0[:,None];c=np.cross(nn,u)/ar0[:,None];ag=np.stack([-b-c,b,c],1)
 def comp(face,g):
  h=np.sum(g*dY[face],2);return sum(B[face[:,i]].multiply(h[:,i,None])for i in range(face.shape[1])).tocsr()
 return np.r_[er,rat],vstack([comp(EE,eg),comp(FF,ag)],format='csr')
def evaluate(c,wantjac=False):
 raw,t,fac,gr=field(c);out={}
 for a in poses:
  Y,V=pos(t,a);r0,om,theta,T,T2,vel,u,Dm=poses[a];det=1+fac*np.sum(gr*u,1)
  # pose values use F32 for exact guard; derivatives F64
  y=(Y*S).astype('<f4').astype(float)/S
  if wantjac:
   q,J=shape(Y,V*fac[:,None]);q=shape(y)
   # true clip derivative derivative, exact polynomial derivative with eps=.015
   s=np.zeros(len(raw))
   for upper in (False,True):
    x=1-raw if upper else raw;m=(x>0)&(x<.015);z=x[m]/.015;s[m]=(36*z-96*z*z+60*z*z*z)/.015*(-1 if upper else 1)
   Jd=Dm.multiply(fac[:,None])+B.multiply((s*np.sum(gr*u,1))[:,None]);out[a]=(y,q,det,J,Jd)
  else:out[a]=(y,shape(y),det)
 return raw,t,out
zero=np.zeros(K);_,t0,ref=evaluate(zero);lims={a:(np.minimum(.5,v[1]),np.maximum(2,v[1]))for a,v in ref.items()}
def assess(c):
 raw,t,r=evaluate(c);err=float(np.maximum(.5*w[asf]-t[asf],0).max(initial=0));per=[];hard=0
 for a,(Y,q,d)in r.items():
  low,high=lims[a];g=int(((q<low-1e-5)|(q>high+1e-5)).sum());new=int((((q<.5)|(q>2))&((ref[a][1]>=.5)&(ref[a][1]<=2))).sum());db=int(((d<.5)|(d>2)).sum());per.append(dict(angle=a,shapeBad=int(((q<.5)|(q>2)).sum()),shapeGuard=g,newShape=new,detBad=db,detMin=float(d.min()),detMax=float(d.max())));hard+=g+db+new
 pe=float(np.abs(t[pin]-w[pin]).max(initial=0));loss=np.maximum(lo-raw[ids],0)+np.maximum(raw[ids]-hi,0)
 return dict(targetSlack=float(loss.sum()),targetOutside=int((loss>1e-7).sum()),maxSlack=float(loss.max()),shapeDetGuard=hard,pinError=pe,softError=err,rows=per,maxWeightDelta=float(np.max(np.abs(t-t0)))),r
# Contact plane guards from all 1177 new baseline-separated triangle pairs
# in two rejected variants. Invert monotone clip to hard RAW scalar bounds.
planes=json.load(open(O/'contact-plane-interval0530.json'));planeids=np.array([r['id'] for r in planes['rows']])+regions[2].start;pvlo=np.array([r['lo']for r in planes['rows']]);pvhi=np.array([r['hi']for r in planes['rows']]);prlo=np.array([unclip(v,True)for v in pvlo]);prhi=np.array([unclip(v,False)for v in pvhi]);prlo=np.minimum(prlo,p0[planeids]);prhi=np.maximum(prhi,p0[planeids]);pmat=vstack([pmat,-B[planeids[np.isfinite(prlo)]],B[planeids[np.isfinite(prhi)]]],format='csr');prhs=np.r_[prhs,p0[planeids[np.isfinite(prlo)]]-prlo[np.isfinite(prlo)],prhi[np.isfinite(prhi)]-p0[planeids[np.isfinite(prhi)]]]
# Interior sample cuts sourced from dense independent n=8 face witnesses of
# previous rejected local variant. Use every barycentric n=8 point on each
# failed parent, at ALL four poses. This is still sampled, not continuous.
wit=json.load(open(O/'local-scalar-12_6-3-guard-sample8-0530.json'))['rows'];coords=[]
for k,x,f in zip(keys,xs,fs):
 ids0=sorted(set(v for q in wit if q['muscle']==k for v in q['badParentIDs']))
 if ids0:
  bary=np.array([q for q in itertools.product(range(9),repeat=3)if sum(q)==8])/8
  coords.extend(np.einsum('bk,nkj->nbj',bary,x[f[ids0]]).reshape(-1,3))
Pcut=np.unique(np.array(coords),axis=0);AC,GC=evalmat((Pcut-ctr)/scale,terms);pc0=AC@c0;gc0=np.stack([g@c0 for g in GC],1)
treec=cKDTree(Pcut);rr=[];cc=[];vv=[];gg=[[],[],[]]
for j,(c,r) in enumerate(CR):
 ix=np.array(treec.query_ball_point(c,r),int);d=Pcut[ix]-c;q=N(d)/r;m=q<1;ix=ix[m];d=d[m];q=q[m];rr.extend(ix);cc.extend([j]*len(ix));vv.extend((1-q)**4*(1+4*q));g=-20*(1-q[:,None])**3*d/r**2
 for a in range(3):gg[a].extend(g[:,a])
BC=csr_matrix((vv,(rr,cc)),shape=(len(Pcut),K));BGC=[csr_matrix((v,(rr,cc)),shape=BC.shape)for v in gg];cutposes={}
for a,(r0,om,theta,T,T2,vel,u,Dm)in poses.items():
 u=np.cross(om,Pcut-r0)+vel;dm=sum(BGC[j].multiply(u[:,j,None])for j in range(3)).tocsr();cutposes[a]=(u,dm)
def interior(c,jac=False):
 raw=pc0+BC@c;t,fac=smoothclip(raw);gr=gc0+np.stack([g@c for g in BGC],1);res={}
 s=np.zeros(len(raw))
 for upper in (False,True):
  x=1-raw if upper else raw;m=(x>0)&(x<.015);z=x[m]/.015;s[m]=(36*z-96*z*z+60*z*z*z)/.015*(-1 if upper else 1)
 for a,(u,dm)in cutposes.items():
  d=1+fac*np.sum(gr*u,1)
  if jac:res[a]=(d,(dm.multiply(fac[:,None])+BC.multiply((s*np.sum(gr*u,1))[:,None])).tocsr())
  else:res[a]=d
 return res
assessOriginal=assess
def assess(c):
 q,r=assessOriginal(c);inter=interior(c);q['interiorWitnessSamples']=len(Pcut);q['interiorRows']=[{'angle':a,'bad':int(((v<.5)|(v>2)).sum()),'range':[float(v.min()),float(v.max())]}for a,v in inter.items()];q['interiorBad']=sum(x['bad']for x in q['interiorRows']);raw,t,fac,grad=field(c);pbad=int(((t[planeids]<pvlo-1e-9)|(t[planeids]>pvhi+1e-9)).sum());q['contactPlaneIntervalBad']=pbad;q['contactPlaneVertices']=len(planeids);q['shapeDetGuard']+=q['interiorBad']+pbad;return q,r
print('extra interior samples',len(Pcut),flush=True)
baseq,_=assess(zero);print('base',baseq,flush=True)
# Linearized LP with per-target slack and coefficient L1. Iterative nonlinear guard.
c=zero.copy();best=baseq;hist=[];nT=len(ids);I=eye(K,format='csr');IT=eye(nT,format='csr');empty=lambda n,m:csr_matrix((n,m));stale=0
# shape constraints generated for all near-bound elements, not just existing bad.
for it in range(12):
 raw,t,ev=evaluate(c,True);hardm=[pmat];hardrhs=[prhs-pmat@c]
 trust=.02 if it<4 else .03
 for a,(d,j) in interior(c,True).items():
  rd=np.asarray(abs(j).sum(1)).ravel();l=np.minimum(np.maximum(d-.5,0),.025);h=np.minimum(np.maximum(2-d,0),.025);ml=(rd>0)&(d-.5<rd*trust+.025);mh=(rd>0)&(2-d<rd*trust+.025)
  hardm.extend([-j[ml],j[mh]]);hardrhs.extend([d[ml]-.5-l[ml],2-d[mh]-h[mh]])
 for a,(Y,rat,det,J,Jd)in ev.items():
  if mode!='orbit':
   # require analytic determinant positive sampled range. Already-passing
   # values retain 0.001 reserve where present.
   d=det[active];j=Jd[active].tocsr();rd=np.asarray(abs(j).sum(1)).ravel();l=np.minimum(np.maximum(d-.5,0),.02);h=np.minimum(np.maximum(2-d,0),.02);ml=(rd>0)&(d-.5<rd*trust+.001);mh=(rd>0)&(2-d<rd*trust+.001)
   hardm.extend([-j[ml],j[mh]]);hardrhs.extend([d[ml]-.5-l[ml],2-d[mh]-h[mh]])
  if mode=='guard':
   L,U=lims[a];rr=np.asarray(abs(J).sum(1)).ravel();ml=(rr>0)&(rat-L<rr*trust+.002);mh=(rr>0)&(U-rat<rr*trust+.002);l=np.minimum(np.maximum(rat-L,0),.0002);h=np.minimum(np.maximum(U-rat,0),.0002)
   hardm.extend([-J[ml],J[mh]]);hardrhs.extend([np.maximum(rat[ml]-L[ml]-l[ml],0),np.maximum(U[mh]-rat[mh]-h[mh],0)])
 M=vstack(hardm,format='csr');rhs=np.concatenate(hardrhs);hn=np.isfinite(hi);ln=np.isfinite(lo)
 mat=vstack([hstack([M,empty(M.shape[0],K+nT)]),hstack([B[ids[hn]],empty(hn.sum(),K),-IT[hn]]),hstack([-B[ids[ln]],empty(ln.sum(),K),-IT[ln]]),hstack([I,-I,empty(K,nT)]),hstack([-I,-I,empty(K,nT)])],format='csr')
 br=np.r_[rhs,hi[hn]-raw[ids[hn]],raw[ids[ln]]-lo[ln],np.zeros(2*K)];obj=np.r_[np.zeros(K),np.full(K,.025),np.ones(nT)]
 sol=linprog(obj,A_ub=mat,b_ub=br,bounds=[(-trust,trust)]*K+[(0,None)]*(K+nT),method='highs-ipm',options={'time_limit':60})
 if not sol.success:print('lp fail',it,sol.message,flush=True);break
 accepted=False
 for step in (1,.5,.25,.125,.0625,.03125):
  trial=c+step*sol.x[:K];q,r=assess(trial)
  if q['pinError']>0 or q['softError']>1e-9:continue
  if mode!='orbit' and any(v['detBad'] for v in q['rows']):continue
  if mode=='guard' and q['shapeDetGuard']:continue
  if q['targetSlack']>=best['targetSlack']-1e-6:continue
  c=trial;best=q;hist.append(dict(iteration=it,step=step,**q));print('ACCEPT',it,step,q,flush=True);accepted=True;break
 if not accepted:
  print('REJECT',it,'last',q,flush=True);stale+=1
  if stale>=2:break
 else:stale=0
 if best['targetSlack']<1e-5:break
q,r=assess(c);report={'scope':__doc__,'tag':tag,'radiusMm':radii,'spacingMm':spacing,'mode':mode,'centersMm':C.tolist(),'radiiMm':rad.tolist(),'coefs':c.tolist(),'baseline':baseq,'history':hist,'final':q,'releaseReady':False}
out=[]
for a,(Y,rat,det)in r.items():
 # calc independently checks full mesh, original pins & source motion.
 loss,ro=calc(Y,det,a,tag);out.append({'angle':a,'loss':loss,'shapeBad':sum(v['edgeBad']+v['areaBad']for v in ro),'nearStationary':sum(v['nearStationary']for v in ro),'rows':ro})
report['allGeometry']=out
(O/(tag+'.json')).write_text(json.dumps(report,indent=2));print('FINAL',tag,q,[(x['angle'],x['shapeBad'],x['nearStationary'])for x in out],flush=True)
