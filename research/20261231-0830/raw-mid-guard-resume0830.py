"""Source raw middle-deltoid guarded contour trial, fixed coherent alternate
bone pose. Target from previously rendered source chart, rigid translation
only. Preserve original owner vertices, all already-good edge/face ratios,
no new or worsened exact triangle pair vs raw groupLift, and sampled bone
depth no new/worse. Endpoint only, not continuous material volume or release."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess,time,re,vtk
from scipy.spatial.transform import Rotation as R
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix,eye,vstack,hstack
from scipy.optimize import linprog
from fractions import Fraction as Qr
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
D=Path('work0330');O=Path('work0830/results');L=O/'lift';A=O/'raw';P=Path('/tmp/gh-composite-stock0830');B=Path('work0700/results/shoulder-rig-bones');T=Path('work0800/results/gh-torso');W=O/'guard-mid-resume';W.mkdir(exist_ok=True);S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();k='v60DeltMid'
X=np.fromfile(A/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;Q0=np.fromfile(L/f'{k}-groupLift.f32','<f4').reshape(-1,3);Q=Q0.astype(float)/S;F=np.fromfile(L/f'{k}-faces.u32','<u4').reshape(-1,3);par=np.fromfile(A/f'{k}-parent.bin','<u4');w=np.fromfile(P/'reference'/f'{k}-weights.bin','<f4');pin=(w[par]==0)|(w[par]==1);n=len(X)
stock=np.fromfile(P/f'{k}-p90-a135-ax0-stock.f32','<f4').reshape(-1,3).astype(float)/S;target=np.fromfile(O/'v60DeltMid-135-sourcechart0700.f32','<f4').reshape(-1,3).astype(float)/S;d=(target-stock)[par];d[pin]=0
# Same actual boundary source faces, only the raw vertices in a 28mm source
# neighborhood are allowed; preserve prior target rather than inventing a silhouette.
attr=json.load(open(L/'contour-attribution0830.json'));c=attr['rows'];ids=np.unique([v for z in c if z['layer']==k for v in z['sourceVertexIDs']]);core=np.flatnonzero(np.isin(par,ids));dist=cKDTree(X[core]).query(X)[0];active=np.flatnonzero((~pin)&(dist<20)&(N(d)>.001));ix=np.full(n,-1,int);ix[active]=np.arange(len(active));nn=len(active)
# Soften target field across raw neighbors without changing baseline.
E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);i,j=E.T;ww=1/np.maximum(N(X[i]-X[j]),.1);M=csr_matrix((np.r_[ww,ww],(np.r_[i,j],np.r_[j,i])),shape=(n,n));den=np.asarray(M.sum(1)).ravel()
for _ in range(3):d=.65*d+.35*(M@d)/np.maximum(den[:,None],1e-12);d[pin]=0
d[ix<0]=0;ee=E[(ix[E]>=0).any(1)];ff=F[(ix[F]>=0).any(1)];le=N(X[ee[:,1]]-X[ee[:,0]]);ar=N(np.cross(X[ff[:,1]]-X[ff[:,0]],X[ff[:,2]]-X[ff[:,0]]));zero=lambda n,m:csr_matrix((n,m))
print('ACTIVE',nn,len(ee),len(ff),'targetMax',N(d).max(),flush=True)
def jac(Vs,G):
 vals=np.sum(G*d[Vs],axis=2).ravel();ci=ix[Vs].ravel();ri=np.repeat(np.arange(len(Vs)),Vs.shape[1]);ok=(ci>=0)&(vals!=0);return csr_matrix((vals[ok],(ri[ok],ci[ok])),shape=(len(Vs),nn))
def shape(Y,jacobian=False):
 z=Y[ee[:,1]]-Y[ee[:,0]];l=N(z);t=Y[ff];u=t[:,1]-t[:,0];v=t[:,2]-t[:,0];c=np.cross(u,v);a=N(c);g=np.r_[l/le,a/ar]
 if not jacobian:return g
 e=z/l[:,None]/le[:,None];q=c/a[:,None];b=np.cross(v,q)/ar[:,None];cc=np.cross(q,u)/ar[:,None];J=vstack([jac(ee,np.stack([-e,e],1)),jac(ff,np.stack([-b-cc,b,cc],1))],format='csr');return g,J
g0=shape(Q);lo=np.minimum(.5,g0);hi=np.maximum(2.,g0)
# all 82 source bones and other 16 muscles; exact baseline identities.
parts={};bones=json.load(open(O/'composite-input0830.json'))['rows'][0]['bones'];spec=json.load(open(P/'receipt.json'))['source'];raw=['v60DeltAnt','v60DeltMid','v60DeltPost']
def add(name,rest,f,p,b=None):
 v=np.fromfile(p,'<f4').reshape(-1,3);fs=np.fromfile(f,'<u4').reshape(-1,3);x=np.fromfile(rest,'<f4').reshape(-1,3);parts[name]={'f':f,'p':p,'F':fs,'V':v,'Y':v.astype(float)/S,'X':x.astype(float)/S,'bone':b}
for s in spec:
 name=s['id']
 if name in raw:add(name,L/f'{name}-rest.f32',L/f'{name}-faces.u32',L/f'{name}-groupLift.f32')
 else:add(name,P/'reference'/f'{name}-rest.bin',P/'reference'/f'{name}-faces.bin',P/f'{name}-p90-a135-ax0-compositeSelected.f32')
for name,b in bones.items():
 add(name,B/f'{name}-rest.f32',B/f'{name}-faces.u32',L/'contacts-groupLift'/f'{name}.f32',b)
man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',(D/'repo/index.html').read_text()).group(1));identity={'q':[0,0,0,1],'rest':[0,0,0],'p':[0,0,0]}
for s in man:
 name=s['id'];add(name,T/f'{name}.f32',T/f'{name}.u32',T/f'{name}.f32',identity)
assert len(parts)==99
base={}
for r in json.load(open(L/'contacts-groupLift'/'receipt.json'))['rows']:
 m,l=r['pair']
 if m==k:base[l]={(i,j):ty for i,j,st,ty in r['hits']}
 elif l==k:base[m]={(j,i):ty for i,j,st,ty in r['hits']}
code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();ns={'Q':Qr};exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'),ns);cl=ns['classifyQ'];rank={'point':0,'segment':1,'area':2}
affected=(ix[F]>=0).any(1);cuts={};locked=set();reference=Q.copy()
def addcut(name,i,j):
 key=(name,i,j)
 if key in cuts:return
 fa=F[i];fb=parts[name]['F'][j];u=reference[fa];v=(reference if name==k else parts[name]['Y'])[fb];ea=np.roll(u,-1,axis=0)-u;eb=np.roll(v,-1,axis=0)-v;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1]);ax=np.vstack([na,nb,np.cross(ea[:,None,:],eb[None,:,:]).reshape(-1,3),np.cross(na,ea),np.cross(nb,eb),np.eye(3)]);z=N(ax);ax=ax[z>1e-14]/z[z>1e-14,None];p=u@ax.T;q=v@ax.T;gap=q.min(0)-p.max(0);rev=p.min(0)-q.max(0);t=np.argmax(np.r_[gap,rev]);g=np.r_[gap,rev][t]
 if g<=1e-10:
  locked.update(int(a)for a in fa if ix[a]>=0)
  if name==k:locked.update(int(a)for a in fb if ix[a]>=0)
  return
 cuts[key]=(ax[t%len(ax)]*(1 if t<len(ax)else -1),fa,fb,float(g))
def buildcuts(Y):
 rr=[];cc=[];vv=[];rhs=[]
 for (name,i,j),(u,fa,fb,gap)in cuts.items():
  v=Y if name==k else parts[name]['Y'];reserve=min(gap*.5,max(gap*.1,.00012))
  for x in fa:
   for y in fb:
    n=len(rhs);co=False
    if ix[x]>=0:rr.append(n);cc.append(ix[x]);vv.append(float(d[x]@u));co=True
    if name==k and ix[y]>=0:rr.append(n);cc.append(ix[y]);vv.append(float(-d[y]@u));co=True
    if co:rhs.append(float((v[y]-Y[x])@u-reserve))
 return csr_matrix((vv,(rr,cc)),shape=(len(rhs),nn)),np.array(rhs)
def exact(Y):
 V=(Y*S).astype('<f4');p=W/'trial.f32';V.tofile(p);bad=[];un=[]
 lo=V.min(0);hi=V.max(0);raw=[tuple(Qr.from_float(float(x))for x in q)for q in V]
 for name,v in parts.items():
  if name!=k and (np.any(hi<v['V'].min(0))or np.any(v['V'].max(0)<lo)):continue
  tmp=W/'tmp.u32';args=[str(D/'strict-broad0330'),str(p),str(parts[k]['f'])]+(['self',str(tmp)]if name==k else [str(v['p']),str(v['f']),str(tmp)]);subprocess.check_output(args,text=True);pairs=np.fromfile(tmp,'<u4').reshape(-1,2);pairs=pairs[affected[pairs[:,0]]|(affected[pairs[:,1]]if name==k else False)];cache={};old=base.get(name,{})
  for i,j in pairs:
   i,j=int(i),int(j);o=old.get((i,j))
   if o=='area':continue
   def get(i):
    i=int(i)
    if name==k:return raw[i]
    if i not in cache:cache[i]=tuple(Qr.from_float(float(x))for x in v['V'][i])
    return cache[i]
   ty,_=cl([raw[a]for a in F[i]],[get(a)for a in v['F'][j]])
   if ty=='separated':continue
   if ty=='degenerate':un.append((name,i,j));continue
   if o is None or rank[ty]>rank[o]:bad.append((name,i,j,ty,o))
 return bad,un
def refine(bad,un):
 for name,i,j,ty,o in bad:
  if o is None:addcut(name,i,j)
  else:
   locked.update(int(a)for a in F[i] if ix[a]>=0)
   if name==k:locked.update(int(a)for a in F[j]if ix[a]>=0)
 for name,i,j in un:
  locked.update(int(a)for a in F[i] if ix[a]>=0)
  if name==k:locked.update(int(a)for a in F[j]if ix[a]>=0)
def refresh(Y):
 global reference,cuts
 keys=list(cuts);reference=Y;cuts={}
 for key in keys:addcut(*key)
# Bone sample guard at all affected edge midpoints and face centroids,
# and all affected vertices. Other geometry is independently exact above.
sid=np.concatenate([np.repeat(active[:,None],3,1),np.c_[ee,ee[:,0]],ff]);sb=np.concatenate([np.tile([1.,0.,0.],(len(active),1)),np.tile([.5,.5,0.],(len(ee),1)),np.full((len(ff),3),1/3)])
samp=lambda Y:np.sum(Y[sid]*sb[:,:,None],1);sx=samp(X);sy=samp(Q);guards=[]
for name,v in parts.items():
 b=v['bone']
 if b is None:continue
 rot=R.from_quat(b['q']);p=np.array(b['p'])/S;r=np.array(b['rest'])/S;q=rot.inv().apply(sy-p)+r;pad=N(d).max()+.2;lb=v['X'].min(0);ub=v['X'].max(0);sel=np.flatnonzero(((q>=lb-pad)&(q<=ub+pad)).all(1))
 if not len(sel):continue
 poly=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(v['X'],deep=True));poly.SetPoints(pt);cs=vtk.vtkCellArray();f=v['F'];cs.SetCells(len(f),numpy_to_vtkIdTypeArray(np.c_[np.full(len(f),3),f].astype(np.int64).ravel(),deep=True));poly.SetPolys(cs)
 if not vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(poly):continue
 di=vtk.vtkImplicitPolyDataDistance();di.SetInput(poly);src=np.array([di.EvaluateFunction(x)for x in sx[sel]]);now=np.array([di.EvaluateFunction(x)for x in q[sel]]);lim=np.minimum(np.maximum(src,-.1)-.1,now);guards.append((name,rot,p,r,sel,di,lim));print('BONE_GUARD',name,len(sel),flush=True)
def boneG(Y,want=False):
 sy=samp(Y);a=[];js=[]
 for name,rot,p,r,sel,di,lim in guards:
  q=rot.inv().apply(sy[sel]-p)+r;v=np.array([di.EvaluateFunction(x)for x in q]);a.append(v-lim)
  if want:
   g=[]
   for x in q:
    n=[0.,0.,0.];di.EvaluateGradient(x,n);g.append(n)
   g=rot.apply(np.array(g));js.append(jac(sid[sel],sb[sel,:,None]*g[:,None,:]))
 return np.concatenate(a),vstack(js,format='csr')if want else None
def candidate(alpha):
 Y=Q.copy();Y[active]+=d[active]*alpha[:,None];Y=(Y*S).astype('<f4').astype(float)/S;assert np.array_equal(Y[pin],Q[pin]);return Y
right=np.array([np.cos(attr['rows'][0]['pixel'][0]*0+5.497787143782138),0,-np.sin(5.497787143782138)]);weight=.02+np.maximum(-(d[active]@right),0)*np.exp(-dist[active]/8)*2
ei=np.repeat(np.arange(len(ee)),2);ej=ix[ee].ravel();ev=np.tile([1.,-1.],len(ee));ok=ej>=0;Da=csr_matrix((ev[ok],(ei[ok],ej[ok])),shape=(len(ee),nn));nd=len(ee);Id=eye(nd,format='csr')
prior=json.load(open(O/'guard-mid-lock'/'receipt.json'));assert prior['activeIDs']==active.tolist()
alpha=np.array(prior['alpha']);hist=prior['history'];events=prior['events'];locked.update(prior['locked']);reference=candidate(alpha)
for ev in events:refine(ev.get('bad',[]),ev.get('unresolved',[]))
print('RESUME',len(cuts),len(locked),float(alpha.max()),flush=True)
oldVal=float(weight@alpha-.08*np.abs(Da@alpha).sum());stale=0;shapeCuts=set();bcuts=set()
def metrics(Y):g=shape(Y);return {'edgeAreaBad':int(((g<.5)|(g>2)).sum()),'newBad':int((((g<.5)|(g>2))&((g0>=.5)&(g0<=2))).sum()),'worseRatio':int(((g<lo-1e-5)|(g>hi+1e-5)).sum()),'maxMoveMm':float(N(Y-Q).max()),'weightedContourGoal':float(weight@alpha)}
for it in range(10):
 Y=candidate(alpha);g,J=shape(Y,True);bm,Jb=boneG(Y,True);cp,cr=buildcuts(Y);trust=.06 if it<4 else .12
 sl=np.r_[g-lo,hi-g];G=vstack([-J,J],format='csr');Gm=np.asarray(abs(G).sum(1)).ravel();mask=(Gm>0)&(sl<Gm*trust+.005)
 if shapeCuts:mask[list(shapeCuts)]=True
 bmag=np.asarray(abs(Jb).sum(1)).ravel();bh=(bmag>0)&(bm<bmag*trust+.02)
 if bcuts:bh[list(bcuts)]=True
 mat=vstack([G[mask],-Jb[bh],cp],format='csr');rhs=np.r_[np.maximum(sl[mask]-np.minimum(np.maximum(sl[mask],0),.00015),0),np.maximum(bm[bh]-np.minimum(np.maximum(bm[bh],0),.001),0),cr]
 norm=np.maximum(1,np.maximum(np.asarray(abs(mat).max(axis=1).toarray()).ravel(),abs(rhs)));mat=mat.multiply(1/norm[:,None]).tocsr();rhs/=norm
 lows=-np.minimum(trust,alpha);highs=np.minimum(trust,1-alpha)
 if locked:
  ix0=ix[list(locked)];lows[ix0]=highs[ix0]=0
 mm=vstack([hstack([mat,zero(mat.shape[0],nd)]),hstack([Da,-Id]),hstack([-Da,-Id])],format='csr');br=np.r_[rhs,-Da@alpha,Da@alpha];obj=np.r_[-weight+.03*alpha,np.full(nd,.08)]
 res=linprog(obj,A_ub=mm,b_ub=br,bounds=list(zip(lows,highs))+[(0,None)]*nd,method='highs-ipm',options={'presolve':False,'time_limit':40,'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
 if not res.success:print('LPFAIL',it,res.message,flush=True);break
 print('LP',it,'residual',float((mat@res.x[:nn]-rhs).max(initial=0)),'cuts',len(cuts),'locks',len(locked),flush=True)
 chosen=False
 for t in (.5,.25,.125,.0625,.03125):
  a=np.clip(alpha+t*res.x[:nn],0,1);V=candidate(a);g=shape(V);b,_=boneG(V);badlo=np.flatnonzero(g<lo-1e-5);badhi=np.flatnonzero(g>hi+1e-5);nb=np.flatnonzero((((g<.5)|(g>2))&((g0>=.5)&(g0<=2))));bb=np.flatnonzero(b<-1e-6);gval=float(weight@a-.08*np.abs(Da@a).sum())
  if not(len(badlo)or len(badhi)or len(nb)or len(bb))and gval>oldVal+1e-6:
   bad,un=exact(V);print('EXACT',it,t,len(bad),len(un),flush=True)
   if not bad and not un:
    alpha=a;oldVal=gval;refresh(V);row=metrics(V);row.update(it=it,step=t,merit=oldVal,cuts=len(cuts),locked=len(locked),minBoneGuardMm=float(b.min(initial=0)));hist.append(row);print('ACCEPT',row,flush=True);chosen=True;break
   refine(bad,un);events.append({'it':it,'step':t,'bad':bad,'unresolved':un})
  if t<=.25:
   for q in np.unique(np.r_[badlo,badhi,nb]):
    vv=ee[q]if q<len(ee)else ff[q-len(ee)];locked.update(int(x)for x in vv if ix[x]>=0)
   if len(bb):
    sampleIDs=np.concatenate([g[4]for g in guards])
    for q in sampleIDs[bb]:locked.update(int(x)for x in sid[q]if ix[x]>=0)
  if t>=.125:shapeCuts.update(map(int,badlo));shapeCuts.update(map(int,len(g)+badhi));bcuts.update(map(int,bb))
  print('REJECT',it,t,'shape',len(badlo)+len(badhi),len(nb),'bone',len(bb),'merit',gval,'move',N(V-Q).max(),flush=True)
 if chosen:stale=0
 else:stale+=1
 V=candidate(alpha);pv=(V*S).astype('<f4');pv.tofile(W/'candidate.f32');(W/'receipt.json').write_text(json.dumps({'scope':__doc__,'activeIDs':active.tolist(),'alpha':alpha.tolist(),'events':events,'history':hist,'shapeBaseBad':int(((g0<.5)|(g0>2)).sum()),'candidateSHA':H(pv.tobytes()),'locked':sorted(locked),'releaseReady':False},separators=(',',':')))
 if stale>=6:break
print('FINAL',len(hist),metrics(candidate(alpha)),flush=True)
