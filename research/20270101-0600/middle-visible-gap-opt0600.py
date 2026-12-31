"""H4 source-relative, actual-visible boundary guide for middle trapezius.
Preserve raw/virtual owner nodes, medial H2 support, existing material
bounds and separating planes for nearby actual fixed triangles. Research
candidate requires exact post-checks; no forced bone coverage."""
from pathlib import Path
import numpy as np,json,hashlib,re,sys,importlib.util,itertools,vtk,subprocess,os,gzip
from scipy.sparse import coo_matrix,csr_matrix,vstack,hstack,eye
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid0600');P=Path('/tmp/lab0600/h3-payload');R=Path('/tmp/stock-broad0300');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();base='middle-shoulder-gap-b0130';tag=sys.argv[1];trust=float(sys.argv[2]);radius=int(sys.argv[3]);z=np.load('research/20270101-0130/'+base+'.npz');Y=z['field'];n=z['n'];h=float(z['step']);T=z['referenceRotation'];N=len(Y)
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
s=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(s[s.index('def scalar('):s.index('def evaluate(Y)')])
gu=json.load(open(os.environ.get('QA_GUIDE',str(G/'middle-visible-guide0600.json'))));assert gu['candidate']==base and gu['guideCount']>0;guides=gu['rows'];GX=np.array([q['source']for q in guides]);target=np.array([q['safeDelta']for q in guides]);gt=np.array([q['weight']for q in guides]);gj,gw=weights(GX,z['lo'],n,h)
owners=z['pinScapula'];extra=np.asarray(json.load(open(os.environ['QA_FEEDBACK']))['temporaryLocks'],int)if os.environ.get('QA_FEEDBACK')else np.empty(0,int);owners=np.union1d(owners,extra)
coord=np.indices(tuple(n)).reshape(3,-1).T;supports=np.unique(gj[gw>1e-12]);near=np.zeros(N,bool)
for i in supports:near|=(np.abs(coord-coord[i]).max(1)<=radius)
active=np.setdiff1d(np.flatnonzero(near),owners);assert len(active)>0;loc=np.full(N,-1,int);loc[active]=np.arange(len(active));nv=3*len(active);ia,ib=tetra_edges(n);mark=loc>=0;aff=np.flatnonzero(mark[ia].any(1)|mark[ib].any(1));A=J(Y,ia[aff],ib[aff],h);vals,GJ=scalar(A,True);aa=loc[ia[aff]];bb=loc[ib[aff]]
g=GJ.transpose(0,1,3,2).reshape(-1,9)/h;ca=np.repeat((aa[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((bb[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);la=np.broadcast_to((aa>=0)[:,None,:,None],(len(aa),7,3,3)).reshape(-1,9);lb=np.broadcast_to((bb>=0)[:,None,:,None],(len(bb),7,3,3)).reshape(-1,9);rv=np.repeat(np.arange(len(aff)*7),9)
M0=coo_matrix((np.r_[g[la],-g[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff)*7,nv)).tocsr();rh0=(vals-lim).ravel();assert rh0.min(initial=0)>-1e-9;rh0=np.maximum(rh0,0);rh0-=np.minimum(.0001,rh0*.5);keep=rh0<np.asarray(abs(M0).sum(1)).ravel()*trust+1e-9;M0=M0[keep];rh0=rh0[keep]
rows=[];cols=[];vv=[];rhs=[]
def cut(nodes,ww,ax,bound):
 v=loc[nodes];m=v>=0
 if not m.any():return
 ix=(3*v[m,None]+np.arange(3)).ravel();c=(ww[m,None]*ax[None,:]).ravel();good=np.abs(c)>1e-14
 if not good.any():return
 i=len(rhs);rows.extend([i]*int(good.sum()));cols.extend(ix[good].tolist());vv.extend(c[good].tolist());rhs.append(float(max(0,bound)))
def rd(p,t,h):
 b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
m=json.load(open(P/'manifest.json'));sr=json.load(open(R/'receipt.json'));pose=next(q for q in sr['poses']if q['angle']==135);rig=pose['meta']['bones'];assert m['rig']['135']==rig
Part=np.load('../grid0100/middle-trap-localh2-base0100-source1630/source.npz');X=Part['sourceMm'];F=Part['faces'];pa=Part['parents'];q=next(q for q in m['rows']if q['kind']=='v59TrapMiddle'and q['mode']=='raw135');V=rd(P/q['hi'],'<f4',q['highSHA']).astype(float)+rd(P/q['lo'],'<f4',q['lowSHA']).astype(float);assert H(V.tobytes())==q['decodedSHA'];assert np.array_equal(F,rd(P/q['f'],'<u4',q['facesSHA']));V=V/S
j,w=weights(X,z['lo'],z['n'],h);moved=(mark[j]&(w>1e-12)).any(1);affected=np.flatnonzero(moved[F].any(1));pts=np.unique(F[affected]);assert len(affected)>0
local=np.load('research/20270101-0100/middle-trap-localh2-base0100.npz');inside=((X[pts]>local['lo']+1e-8)&(X[pts]<local['lo']+2*(local['n']-1)-1e-8)).all(1);assert not inside.any()
print('guide',len(guides),'active',len(active),'faces',len(affected),'material constraints',M0.shape[0],flush=True)
fd=G/(tag+'-affected.u32');F[affected].tofile(fd);vp=G/(tag+'-base.f64');(V*S).astype('<f8').tofile(vp)
def sat(a,b):
 ea=a[[1,2,0]]-a;eb=b[[1,2,0]]-b;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1]);ax=np.r_[na[None,:],nb[None,:],np.cross(ea[:,None,:],eb[None,:,:]).reshape(-1,3),np.cross(na,ea),np.cross(nb,eb)];norm=np.linalg.norm(ax,axis=1);ax=ax[norm>1e-14]/norm[norm>1e-14,None];A=a@ax.T;B=b@ax.T
 d1=B.min(0)-A.max(0);d2=A.min(0)-B.max(0);d=np.r_[d1,d2];i=int(d.argmax());return float(d[i]),ax[i]if i<len(ax)else -ax[i-len(ax)]
ns=[]
for st in sr['source']:
 k=st['id']
 if k=='v59TrapMiddle':continue
 q=next((x for x in m['rows']if x['kind']==k and x['mode']in ['raw135','pose-135']),None)
 if q:
  v=rd(P/q['hi'],'<f4',q['highSHA']).astype(float)+rd(P/q['lo'],'<f4',q['lowSHA']).astype(float);assert H(v.tobytes())==q['decodedSHA'];f=P/q['f'];F0=rd(f,'<u4',q['facesSHA']);p=G/(k+'-actual.f64');v.tofile(p);typ='<f8'
 else:
  q=pose['files'][k];p=R/q['name'];v=rd(p,'<f4',q['sha']);q=st['files']['faces'];f=R/'reference'/q['name'];F0=rd(f,'<u4',q['sha']);typ='<f4'
 ns.append(dict(id=k,pos=str(p),faces=str(f),dtype=typ,posSHA=H(v.tobytes()),facesSHA=H(F0.tobytes()),closed=bool(next((q for q in m['rows']if q['kind']==k and q['mode']in ['raw135','pose-135']),None))))
assert len(ns)==16
nearStats=[];low=V[pts].min(0)-trust*1.8;high=V[pts].max(0)+trust*1.8
for x in ns:
 v=rd(x['pos'],x['dtype'],x['posSHA']).astype(float)/S;f=rd(x['faces'],'<u4',x['facesSHA'])
 if (v.min(0)>high).any()or(v.max(0)<low).any():continue
 fname='f64:'+x['pos']if x['dtype']=='<f8'else x['pos'];out=G/(tag+'-'+x['id']+'-near.u32')
 proof=json.loads(subprocess.check_output(['../contact1000/near-triangle-guard1600',str(vp),str(fd),fname,x['faces'],str(out),str((trust*1.75+1e-8)*S)],text=True));pairs=np.fromfile(out,'<u4').reshape(-1,2);assert len(pairs)==proof['exactCandidates']
 old=len(rhs);protected=0;touch=0
 for i0,k0 in pairs:
  f0=int(affected[int(i0)]);ids=F[f0];B=v[f[int(k0)]];gap,ax=sat(V[ids],B)
  if gap<=1e-9:touch+=1;continue
  bound=float((B@ax).min()-min(.2*gap,max(.05*gap,1e-8)))
  for u in ids:cut(j[u],w[u],ax,bound-float(V[u]@ax))
  protected+=1
 nearStats.append(dict(neighbor=x['id'],near=len(pairs),protected=protected,touch=touch,cuts=len(rhs)-old));print(nearStats[-1],flush=True)
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
E=np.unique(np.sort(F[affected][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Xc=np.vstack([X[pts],X[E].mean(1),X[F[affected]].mean(1)]);Yc=np.vstack([V[pts],V[E].mean(1),V[F[affected]].mean(1)]);jc,wc=weights(Xc,z['lo'],n,h)
assert np.max(abs(np.einsum('ij,ijk->ik',wc,Y[jc])-Yc))<1e-7
rad=np.sqrt(3)*trust+1e-6;atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={x['id']:x for x in atlas['verified']};html=Path('index.html').read_text();mb=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mb});assert len(bones)==82
checks=[]
for bone,fn in bones.items():
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idmap[p.stem]['sha256'];rd0=vtk.vtkSTLReader();rd0.SetFileName(str(p));rd0.Update();o=rd0.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);Vb=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];Fb=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4')
 rr=rig.get(bone);rot=Rotation.from_quat(rr['q'])if rr else Rotation.identity();bp=np.asarray(rr['p'])/S if rr else np.zeros(3);br=np.asarray(rr['rest'])/S if rr else np.zeros(3);Q=rot.inv().apply(Yc-bp)+br;sel=np.flatnonzero(((Q>=Vb.min(0)-rad)&(Q<=Vb.max(0)+rad)).all(1))
 if not len(sel):continue
 with nd.Mesh(Vb,Fb)as bm:ds,_,_,fl,_=bm.query(Xc[sel],threads=3);d0,fi,bc,fl0,_=bm.query(Q[sel],threads=3)
 reserve=np.maximum(-ds,0);rel=Q[sel]-np.einsum('ij,ijk->ik',bc,Vb[Fb[fi]]);norm=np.linalg.norm(rel,axis=1);grad=rot.apply(rel/np.maximum(norm[:,None],1e-30)*np.sign(d0)[:,None]);bad=((fl!=0)&(abs(ds)>1e-6))|((fl0!=0)&(abs(d0)>1e-6));slack=d0-np.minimum(d0,-reserve-.085);guard=np.flatnonzero((slack<rad)|bad)
 for t in guard:
  i=sel[t]
  if bad[t]or norm[t]<1e-10:
   for ax in np.eye(3):cut(jc[i],wc[i],ax,0);cut(jc[i],wc[i],-ax,0)
  else:cut(jc[i],wc[i],-grad[t],slack[t])
 rec=dict(bone=bone,points=len(sel),guard=len(guard),uncertain=int(bad.sum()),adverse=int((np.maximum(-d0,0)-reserve>.1).sum()));checks.append(rec);print(rec,flush=True)
# Closed actual raw muscles: prevent additional inward normal depth
# in affected neighborhood independently of original source overlap.
for x in ns:
 if not x['closed']:continue
 v=rd(x['pos'],x['dtype'],x['posSHA']).astype(float)/S;f=rd(x['faces'],'<u4',x['facesSHA']);sel=np.flatnonzero(((Yc>=v.min(0)-rad)&(Yc<=v.max(0)+rad)).all(1))
 if not len(sel):continue
 with nd.Mesh(v,f)as M:d,fi,bc,fl,_=M.query(Yc[sel],threads=3)
 rel=Yc[sel]-np.einsum('ij,ijk->ik',bc,v[f[fi]]);norm=np.linalg.norm(rel,axis=1);grad=rel/np.maximum(norm[:,None],1e-30)*np.sign(d)[:,None];bad=(fl!=0)&(abs(d)>1e-6);slack=d-np.minimum(d,-.004);guard=np.flatnonzero((slack<rad)|bad)
 for t in guard:
  i=sel[t]
  if bad[t]or norm[t]<1e-10:
   for ax in np.eye(3):cut(jc[i],wc[i],ax,0);cut(jc[i],wc[i],-ax,0)
  else:cut(jc[i],wc[i],-grad[t],slack[t])
 checks.append(dict(muscle=x['id'],points=len(sel),guard=len(guard),uncertain=int(bad.sum())))
# Smooth ambient displacement along axis-neighbor grid edges.
for p in active:
 for a in range(3):
  for sign in [-1,1]:
   c=coord[p].copy();c[a]+=sign
   if np.any(c<0)or np.any(c>=n):continue
   q=np.ravel_multi_index(c,tuple(n))
   if mark[q]and q<p:continue
   for ax in np.eye(3):cut(np.array([p,q]),np.array([1.,-1.]),ax,trust*.5);cut(np.array([p,q]),np.array([-1.,1.]),ax,trust*.5)
creaseGuard=0
if os.environ.get('QA_CREASE'):
 def normg(t):
  u=t[1]-t[0];v=t[2]-t[0];n=np.cross(u,v);L=np.linalg.norm(n);assert L>1e-12;return u,v,n/L,L
 def grad_cos(t,other):
  u,v,n,L=normg(t);g=(other-(n@other)*n)/L;gb=np.cross(v,g);gc=np.cross(g,u);return np.array([-gb-gc,gb,gc])
 for rec in json.load(open(os.environ['QA_CREASE'])):
  a,b=rec['adjacentFaces'];i0,i1=F[a],F[b];A=V[i0];B=V[i1];n0=normg(A)[2];n1=normg(B)[2]
  assert abs(float(np.rad2deg(np.arccos(np.clip(n0@n1,-1,1))))-rec['dihedralDeg'])<1e-6
  ids=np.r_[i0,i1];grad=np.r_[grad_cos(A,n1),grad_cos(B,n0)]
  nodes=j[ids].ravel();value=(w[ids,:,None]*grad[:,None,:]).reshape(-1,3);uu=np.unique(nodes);agg=np.zeros((len(uu),3));np.add.at(agg,np.searchsorted(uu,nodes),value);mask=loc[uu]>=0
  if not mask.any():continue
  gg=-agg[mask].ravel();ci=(3*loc[uu[mask],None]+np.arange(3)).ravel();good=np.abs(gg)>1e-14
  if not good.any():continue
  rows.extend([len(rhs)]*int(good.sum()));cols.extend(ci[good].tolist());vv.extend(gg[good].tolist());rhs.append(0.0);creaseGuard+=1
 print('visible crease nonworsening constraint rows',creaseGuard,flush=True)
M1=coo_matrix((vv,(rows,cols)),shape=(len(rhs),nv)).tocsr();rhs=np.asarray(rhs);ke=rhs<np.asarray(abs(M1).sum(1)).ravel()*trust+1e-10;M1=M1[ke];rhs=rhs[ke]
ball=[]
if os.environ.get('QA_BALL'):
 bpath=Path(os.environ['QA_BALL']);rec=json.load(gzip.open(bpath,'rt') if bpath.suffix=='.gz' else open(bpath));assert rec['base']==base+'-hybrid'
 for q in rec['rows']:
  p=np.asarray(q['source']);jj,ww=weights(p[None,:],z['lo'],n,h)
  if not (mark[jj]&(ww>1e-12)).any():continue
  rv0=np.array(q['r']);radius=float(q['radius']);assert np.linalg.norm(rv0)<=radius+1e-8 and radius>0
  ball.append((jj[0],ww[0],rv0,radius))
 print('active reciprocal clavicle balls',len(ball),flush=True)
def ball_cuts(dd):
 rr=[];cc=[];vv=[];rhs=[];worst=0.
 for j0,w0,r0,rad0 in ball:
  u=r0-np.sum(dd[j0]*w0[:,None],axis=0);L=np.linalg.norm(u)
  if L<=rad0+1e-9:continue
  ax=-u/L;bound=rad0-float(u@r0)/L;assert bound>=-1e-8
  z0=loc[j0];mask=z0>=0;coef=(w0[mask,None]*ax[None,:]).ravel();cols=(3*z0[mask,None]+np.arange(3)).ravel();good=np.abs(coef)>1e-14
  if not good.any():continue
  rr.extend([len(rhs)]*int(good.sum()));cc.extend(cols[good].tolist());vv.extend(coef[good].tolist());rhs.append(max(0,bound));worst=max(worst,L-rad0)
 return coo_matrix((vv,(rr,cc)),shape=(len(rhs),nv)).tocsr(),np.array(rhs),worst
def nonlinear_material_cuts(dd):
 A=J(Y+dd,ia[aff],ib[aff],h);values,grad=scalar(A,True)
 bad=values<lim+1e-7
 if not bad.any():return csr_matrix((0,nv)),np.empty(0),0
 # Build -derivative at the proposed interior field. Add only constraints
 # that still admit the exact original zero move, preserving rollback.
 gg=grad.transpose(0,1,3,2).reshape(-1,9)/h
 M=coo_matrix((np.r_[gg[la],-gg[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff)*7,nv)).tocsr()
 rr0=(values-lim-1e-7).ravel()+M@dd[active].ravel()
 choose=bad.ravel()&(rr0>=0)
 return M[choose],rr0[choose],int(bad.sum())

if ball and os.environ.get('QA_POLY_BALL'):
 # Sufficient linear ball enclosure: each displacement component is
 # bounded by trust, so ||d||^2 <= trust * ||d||_1. For each sign vector,
 # (-2*r + trust*sign) dot d <= radius^2 - ||r||^2 guarantees the
 # unchanged baseline witness remains within the original radius.
 pr=[];pc=[];pv=[];ph=[]
 for j0,w0,r0,rad0 in ball:
  ids=loc[j0];mask=ids>=0;bound=rad0*rad0-float(r0@r0);assert bound>=-1e-8
  for sign in itertools.product([-1.,1.],repeat=3):
   ax=-2*r0+trust*np.asarray(sign);coef=(w0[mask,None]*ax[None,:]).ravel();cols=(3*ids[mask,None]+np.arange(3)).ravel();good=np.abs(coef)>1e-14
   if not good.any():continue
   pr.extend([len(ph)]*int(good.sum()));pc.extend(cols[good].tolist());pv.extend(coef[good].tolist());ph.append(max(0,bound))
 M1=vstack([M1,coo_matrix((pv,(pr,pc)),shape=(len(ph),nv)).tocsr()],format='csr');rhs=np.r_[rhs,ph]
 print('conservative linear ball rows',len(ph),flush=True)
obj=np.zeros((N,3))
for i,t in enumerate(target):np.add.at(obj,gj[i],gw[i,:,None]*t/max(np.linalg.norm(t),1e-12)*gt[i])
v=obj[active].ravel();v/=max(np.abs(v).max(initial=0),1e-12);I=eye(nv,format='csr');history=[]
for it in range(int(os.environ.get('QA_MAX_ITER','10'))):
 A0=vstack([M0,M1],format='csr');b0=np.r_[rh0,rhs];Z=csr_matrix((A0.shape[0],nv));mat=vstack([hstack([A0,Z]),hstack([I,-I]),hstack([-I,-I])],format='csr')
 ans=linprog(np.r_[-v,np.full(nv,.008)],A_ub=mat,b_ub=np.r_[b0,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':90,'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8});assert ans.success,ans.message
 dd=np.zeros_like(Y);dd[active]=ans.x[:nv].reshape(-1,3);assert np.array_equal(dd[owners],np.zeros_like(dd[owners]))
 B,BR,worst=ball_cuts(dd);C,CR,nviol=nonlinear_material_cuts(dd) if os.environ.get('QA_MATERIAL_CUTS') else (csr_matrix((0,nv)),np.empty(0),0)
 hist=dict(iteration=it,ballCuts=len(BR),worstBallMm=float(worst),materialCuts=len(CR),materialNearViolation=nviol)
 history.append(hist);print(hist,flush=True)
 if not len(BR) and not len(CR):break
 M1=vstack([M1,B,C],format='csr');rhs=np.r_[rhs,BR,CR]
for scale in [1,.5,.25,.125]:
 new=Y+scale*dd;val=scalar(J(new,ia,ib,h));viol=int((val<lim-1e-12).any(1).sum());progress=np.sum(np.einsum('ij,ijk->ik',gw,(new-Y)[gj])*target,axis=1)/np.maximum(np.linalg.norm(target,axis=1),1e-12);print('ALPHA',scale,'viol',viol,'guide progress',float(progress.mean()),flush=True)
 B0,BR0,worst0=ball_cuts(scale*dd)
 if not viol and not len(BR0):
  a=dict(z);a['field']=new;np.savez_compressed(D/(tag+'.npz'),**a)
  q=dict(scope=__doc__,tag=tag,base=base,guidePoints=len(guides),activeNodes=len(active),temporaryFeedbackLocks=extra.tolist(),trust=trust,alpha=scale,guideMeanProgressMm=float(progress.mean()),guideImproved=int((progress>0).sum()),maxDeltaMm=float(np.linalg.norm(new-Y,axis=1).max()),constraintRows=int(A0.shape[0]),ballHistory=history,activeClavicleBalls=len(ball),creaseGuardRows=creaseGuard,nearStats=nearStats,depthChecks=checks,fieldSHA=H(new.tobytes()),releaseReady=False);(G/(tag+'.json')).write_text(json.dumps(q,indent=2));print('CANDIDATE',tag,flush=True);break
else:raise RuntimeError('no material-valid trial')
