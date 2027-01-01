"""Independent fresh common deltoid chart with source-derived rigid frames,
material projection, source-reserve bone correction, and source-separated
muscle pair directional soft guards. Native visible contour and source-near
rim targets are distinct from anatomy. No earlier rejected field is loaded
as a solver state. Exact final material/contacts/crease/display separate."""
from pathlib import Path
import os,sys,time,json,hashlib,gzip,importlib.util,re,vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.sparse import coo_matrix,diags
sys.argv=[sys.argv[0],'6','0,0,0']
s=Path('research/20261231-2030/shared-midpost-chart2030.py').read_text();exec(compile(s[:s.index('for wt in [0.,.01')].split("# Preserve posterior checked shape")[0], 'original-source-frames','exec'))
G=Path('../grid1130');O=Path('research/20270101-1100');R0=Path('research/20270101-1030');R1=Path('research/20270101-1130');tag='shared-contact-contour-dynamic1130';start=time.time();cap=float(os.environ.get('QA_SECONDS','420'));spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
# No previous rejected geometry copied. All fixed owner values computed above.
print('fresh seed',base,'owner nodes',len(fixed),flush=True)
def matrix(X):
 j,w=weights(X,lo,n,h);return coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),N)).tocsr()
# soft visual targets: actual native stock-comparator silhouette source points
# (all1727 independently passed the two primary bone point checks).
gg=json.load(gzip.open(O/'posterior-native-contour-guides1100.json.gz'));visual=[]
for k in ['v60DeltMid','v60DeltPost']:
 d={}
 for q in gg:
  if q['muscle']!=k:continue
  key=tuple(np.floor(np.asarray(q['sourceMm'])/2).astype(int))
  if key not in d or q['stockSilhouetteDistancePx']>d[key]['stockSilhouetteDistancePx']:d[key]=q
 visual+=list(d.values())
GX=np.array([q['sourceMm']for q in visual]);GT=np.array([q['sameRawBaryStockMm']for q in visual]);WG=matrix(GX);gm=np.zeros(len(GX))
for k,m0 in [('v60DeltMid',350.),('v60DeltPost',700.)]:
 sel=np.array([q['muscle']==k for q in visual]);raw=np.minimum(35,np.array([q['stockSilhouetteDistancePx']for q in visual])[sel]);gm[sel]=m0*raw/raw.sum()
# genuine source-near rim: original raw stock proximal and fresh actual reveal;
# do not impose coverage on source-far occlusion pixels.
r0=json.load(gzip.open(R0/'posterior-raw-source-targets1030.json.gz'));r1=json.load(gzip.open(R1/'fresh-native-bone-reveal-guides1130.json.gz'));rim={}
for r in r0:
 if r['rawAllOwner']:continue
 p0=np.array(r['rawSourceMm']);rim[('v60DeltPost','scapula',*np.floor(p0/2).astype(int))]=(p0,np.array(r['targetSourceScapulaFrameMm']))
for r in r1:
 if r['rawOwner']:continue
 p0=np.array(r['rawSourceMm']);rim[(r['muscle'],r['bone'],*np.floor(p0/2).astype(int))]=(p0,np.array(r['targetOriginalBoneFrameMm']))
RX=np.array([p[0]for p in rim.values()]);RT=np.array([p[1]for p in rim.values()]);WR=matrix(RX);rm=np.full(len(RX),180./len(RX))
# Closed shoulder bones: exact source reserve, true owner nodes unchanged.
ix={x['id']:x for x in json.load(gzip.open('research/20261231-0300/atlas-receipt0300.json.gz'))['verified']};B=[]
for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ix[p.stem]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(p));reader.Update();o=reader.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);BV=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];BF=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);rr=rig[k];rot=Rotation.from_quat(rr['q']);bp=np.asarray(rr['p'])/S;br=np.asarray(rr['rest'])/S;B.append((k,BV,BF,rot,bp,br,nd.Mesh(BV,BF)))
def sourceReserve(X,row):
 k,BV,BF,rot,bp,br,M=row;d,_,_,fl,_=M.query(X,threads=3);return np.maximum(-d,0),(fl!=0)&(abs(d)>1e-6)
def depth(Y,row,res,unc):
 k,BV,BF,rot,bp,br,M=row;Z=rot.inv().apply(Y-bp)+br;sel=np.flatnonzero(((Z>=BV.min(0)-.5)&(Z<=BV.max(0)+.5)).all(1));d,fi,bc,fl,_=M.query(Z[sel],threads=3);bad=((fl!=0)&(abs(d)>1e-6))|unc[sel];ex=np.maximum(-d,0)-res[sel];pt=np.einsum('ij,ijk->ik',bc,BV[BF[fi]]);v=Z[sel]-pt;L=np.linalg.norm(v,axis=1);grad=rot.apply(v/np.maximum(L[:,None],1e-20)*np.sign(d)[:,None]);return sel,ex,bad,grad
# Project *stock targets*, not source geometry, using source-relative depth.
# Owner coordinates stay exact. Source contact regions where stock itself
# penetrates are not forced to reproduce that stock error.
target=stockGuide.copy();res0=[sourceReserve(Xall,b)for b in B];before=[];after=[]
for it in range(3):
 for b,(res,unc)in zip(B,res0):
  sel,ex,bad,gr=depth(target,b,res,unc);m=(ex>.05)&~bad&(wAll[sel]!=0)&(wAll[sel]!=1)
  if it==0:before.append(dict(bone=b[0],overP1=int((ex>.1).sum()),uncertain=int(bad.sum())))
  target[sel[m]]+=gr[m]*np.maximum(ex[m]-.025,0)[:,None]
for b,(res,unc)in zip(B,res0):
 sel,ex,bad,gr=depth(target,b,res,unc);after.append(dict(bone=b[0],overP1=int((ex>.1).sum()),uncertain=int(bad.sum())))
for o in [0,1]:assert np.array_equal(target[wAll==o],stockGuide[wAll==o])
print('stock target source-relative depth',before,after,flush=True)
LS=W.T@diags(massAll)@W+WG.T@diags(gm)@WG+WR.T@diags(rm)@WR;rhsS=W.T@(massAll[:,None]*target)+WG.T@(gm[:,None]*GT)+WR.T@(rm[:,None]*RT)
# All raw source vertices + original triangle centroids, independent
# full sample set for bone correction. Exact child edges audited afterward.
XS=[];KS=[]
for i,p in enumerate(parts):
 X=p['raw'];F=p['faces'];v=np.r_[X,X[F].mean(1)];XS.append(v);KS.extend([i]*len(v))
XS=np.concatenate(XS);KS=np.array(KS);WS=matrix(XS);rs=[sourceReserve(XS,b)for b in B];sourceBins=np.floor(XS/3).astype(int)
# Source-separated fixed stock neighbor pair soft plane guides. No signed
# inside claim for open stock mesh, and no failed field positions used.
def rd(q,path,t,d=3):
 b=(path/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,t).reshape(-1,d)
mx=[];mt=[];mn=[];mk=[];labels=[]
for f in sorted(O.glob('fresh-*-source-contact-ledger1100.json.gz')):
 q=json.load(gzip.open(f));k,l=q['A'],q['B'];pm=next(x for x in parts if x['k']==k);st=next(x for x in sr['source']if x['id']==l);A=rd(st['files']['rest'],R/'reference','<f4').astype(float)/S;F=rd(st['files']['faces'],R/'reference','<u4');AV=rd(pose['files'][l],R,'<f4').astype(float)/S;ar=np.array([[a['parentA'],a['parentB']]for a in q['witnesses']],int);T0=A[F[ar[:,1]]];T1=AV[F[ar[:,1]]];P0=pm['raw'][pm['faces'][ar[:,0]]];P0=np.concatenate([P0,(P0+P0[:,[1,2,0]])/2,P0.mean(1)[:,None,:]],axis=1)
 N0=np.cross(T0[:,1]-T0[:,0],T0[:,2]-T0[:,0]);N1=np.cross(T1[:,1]-T1[:,0],T1[:,2]-T1[:,0]);L0=np.linalg.norm(N0,axis=1);L1=np.linalg.norm(N1,axis=1);validFace=(L0>1e-9)&(L1>1e-9);N0=N0/np.maximum(L0[:,None],1e-20);N1=N1/np.maximum(L1[:,None],1e-20);sg=np.einsum('ijk,ik->ij',P0-T0[:,0,None,:],N0);valid=validFace[:,None]&(abs(sg)>.10);i,j=np.where(valid);mx.append(P0[i,j]);mt.append(T1[i]);mn.append(N1[i]*np.sign(sg[i,j])[:,None]);mk.extend([len(labels)]*len(i));labels.append(k+'--'+l)
MX=np.concatenate(mx);MT=np.concatenate(mt);MN=np.concatenate(mn);MK=np.array(mk);WM=matrix(MX)
def point_tri_dist(P,T):
 a=T[:,1]-T[:,0];b=T[:,2]-T[:,0];d=P-T[:,0];aa=np.einsum('ij,ij->i',a,a);ab=np.einsum('ij,ij->i',a,b);bb=np.einsum('ij,ij->i',b,b);ad=np.einsum('ij,ij->i',a,d);bd=np.einsum('ij,ij->i',b,d);den=aa*bb-ab*ab;u=(bb*ad-ab*bd)/np.maximum(den,1e-25);v=(aa*bd-ab*ad)/np.maximum(den,1e-25);inside=(u>=0)&(v>=0)&(u+v<=1);nearest=T[:,0]+u[:,None]*a+v[:,None]*b;dd=np.linalg.norm(P-nearest,axis=1);edge=[]
 for i in range(3):
  U=T[:,i];V=T[:,(i+1)%3];E=V-U;t=np.clip(np.einsum('ij,ij->i',P-U,E)/np.maximum(np.einsum('ij,ij->i',E,E),1e-25),0,1);edge.append(np.linalg.norm(P-(U+t[:,None]*E),axis=1))
 return np.where(inside,dd,np.min(edge,axis=0))
def muscleGuide(Y):
 P=WM@Y;dist=point_tri_dist(P,MT);signed=np.einsum('ij,ij->i',P-MT[:,0],MN);sel=np.flatnonzero((dist<3.0)&(signed<.05));extra=np.maximum(.05-signed[sel],0);target=P[sel]+MN[sel]*np.minimum(extra,3.05)[:,None];rows=[dict(pair=label,nearWrongSide=int((MK[sel]==i).sum()),severity=float(np.sum(np.minimum(extra[MK[sel]==i],3.05)**2)),maxCorrectionMm=float(extra[MK[sel]==i].max(initial=0)))for i,label in enumerate(labels)];weights0=np.zeros(len(sel))
 for i in range(len(labels)):
  j=np.flatnonzero(MK[sel]==i);u=np.maximum(extra[j],.05);weights0[j]=650*u/max(u.sum(),1e-20)
 return rows,WM[sel],target,weights0
# Independent reciprocal guard from the exact source-conforming H6 topology.
# The candidate chart is evaluated in binary64 for the optimizer; its final
# exact encoded positions and tests remain separate.
CP=Path('../grid1400/shared-midpost-canonical-partition-h6-p000');CS='shared-midpost-canonical-partition2100';ca=np.load(CP/(CS+'.npz'));cr=json.load(open(CP/(CS+'.json')));assert H(ca['faces'].tobytes())==cr['facesSHA']and H(ca['parent'].tobytes())==cr['parentsSHA']and cr['closedEdgeIncidence2']and cr['exactAreaConservedAllNondegenerateCutParents'];cx=ca['source'].astype(float)/S;cf=ca['faces'];cp=ca['parent'];ranges=json.load(open('../grid1400/shared-midpost-canonical2100/manifest.json'))['ranges'];recipData={}
for rg in ranges:
 k=rg['id'];sel=(cp>=rg['faceStart'])&(cp<rg['faceEnd']);ff=cf[sel];ids0=np.union1d(np.arange(rg['vertexStart'],rg['vertexEnd']),np.unique(ff));F0=np.searchsorted(ids0,ff).astype('<u4');X0=cx[ids0];p0=next(x for x in parts if x['k']==k);orig=p0['raw'];origF=p0['faces'];data=[]
 with nd.Mesh(orig,origF)as OM:
  for row in B:
   name,BV,BF,rot,bp,br,M=row
   I=np.unique(BF);E0=np.unique(np.sort(BF[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);q0=np.vstack([BV[I],BV[E0].mean(1),BV[BF].mean(1)]);q1=rot.apply(q0-br)+bp;reserve=np.zeros(len(q0));bad=np.zeros(len(q0),bool);ss=((q0>=orig.min(0)-1)&(q0<=orig.max(0)+1)).all(1)
   if ss.any():
    d,_,_,fs,_=OM.query(q0[ss],threads=3);reserve[ss]=np.maximum(-d,0);bad[ss]=(fs!=0)&(abs(d)>1e-6)
   data.append((name,q1,reserve,bad))
 recipData[k]=(X0,F0,matrix(X0),data)
print('reciprocal exact source chart',[(k,len(x[0]),len(x[1]),sum(len(q[1])for q in x[3]))for k,x in recipData.items()],flush=True)
def reciprocalGuide(Y):
 rows=[];MW=[];TP=[];mass=[]
 for k,(X0,F0,W0,data)in recipData.items():
  V0=W0@Y;lower=V0.min(0)-1;upper=V0.max(0)+1
  with nd.Mesh(V0,F0)as M:
   for name,Q0,res,unc in data:
    i=np.flatnonzero(((Q0>=lower)&(Q0<=upper)).all(1));d,fi,bc,fl,_=M.query(Q0[i],threads=3);bad=((fl!=0)&(abs(d)>1e-6))|unc[i];ex=np.maximum(-d,0)-res[i];rows.append(dict(bone=name+'To'+k,points=len(i),overP1=int((ex>.1).sum()),severity=float(np.sum(np.maximum(ex-.05,0)**2)),maxExtraMm=float(ex.max(initial=0)),uncertain=int(bad.sum()),midOverP1=int((ex>.1).sum())if k=='v60DeltMid'else 0,postOverP1=int((ex>.1).sum())if k=='v60DeltPost'else 0))
    s0=np.flatnonzero((ex>.05)&~bad);src=np.einsum('ij,ijk->ik',bc[s0],X0[F0[fi[s0]]]);pt=np.einsum('ij,ijk->ik',bc[s0],V0[F0[fi[s0]]]);v=Q0[i[s0]]-pt;L=np.linalg.norm(v,axis=1);seen={}
    for j0 in range(len(s0)):
     if L[j0]<1e-10:continue
     key=tuple(np.floor(src[j0]/3).astype(int))
     if key not in seen or ex[s0[j0]]>ex[s0[seen[key]]]:seen[key]=j0
    j0=np.asarray(list(seen.values()),int)
    if not len(j0):continue
    Wq=matrix(src[j0]);g=v[j0]/L[j0,None];delta=np.maximum(ex[s0[j0]]-.025,0);MW.append(Wq);TP.append(Wq@Y+g*delta[:,None]);u=np.minimum(ex[s0[j0]],6);u*=1400./max(u.sum(),1e-20);mass.append(u)
 from scipy.sparse import vstack
 return rows,MW,TP,mass
def boneGuide(Y):
 P=WS@Y;rows=[];Wg=[];Tg=[];wg=[]
 for b,(res,unc)in zip(B,rs):
  sel,ex,bad,gr=depth(P,b,res,unc);good=(ex>.05)&~bad;rows.append(dict(bone=b[0],points=len(sel),overP1=int((ex>.1).sum()),severity=float(np.sum(np.maximum(ex-.05,0)**2)),maxExtraMm=float(ex.max(initial=0)),uncertain=int(bad.sum()),midOverP1=int(((ex>.1)&(KS[sel]==0)).sum()),postOverP1=int(((ex>.1)&(KS[sel]==1)).sum())))
  # Actual probes rebuild every outer iteration, select maximal excess per
  # original 3mm bin (separate muscle groups) to avoid densest grid weighting.
  seen={}
  for i in np.flatnonzero(good):
   v=sel[i];key=(int(KS[v]),*sourceBins[v])
   if key not in seen or ex[i]>ex[seen[key]]:seen[key]=i
  jj=np.asarray(list(seen.values()),int)
  if not len(jj):continue
  ii=sel[jj];T=P[ii]+gr[jj]*np.maximum(ex[jj]-.025,0)[:,None];u=np.maximum(ex[jj],.05);u=np.minimum(u,6)
  for m0 in [0,1]:
   k0=KS[ii]==m0
   if k0.any():u[k0]*=1200./u[k0].sum()
  Wg.append(WS[ii]);Tg.append(T);wg.append(u)
 rr1,ww1,tt1,mm1=reciprocalGuide(Y);rows+=rr1;Wg+=ww1;Tg+=tt1;wg+=mm1
 from scipy.sparse import vstack
 return rows,vstack(Wg,format='csr')if Wg else coo_matrix((0,N)).tocsr(),np.vstack(Tg)if Tg else np.empty((0,3)),np.concatenate(wg)if wg else np.empty(0)
# Smooth second differences of grid coordinates, no frozen temporary nodes.
coord=np.indices(tuple(n)).reshape(3,-1).T;aa2=[];cc2=[];vv2=[];m0=0
for axis in range(3):
 ii=np.flatnonzero((coord[:,axis]>0)&(coord[:,axis]<n[axis]-1));st=int(np.prod(n[axis+1:]));aa2.extend(np.repeat(np.arange(m0,m0+len(ii)),3));cc2.extend(np.c_[ii-st,ii,ii+st].ravel());vv2.extend(np.tile([1.,-2.,1.],len(ii)));m0+=len(ii)
SM=coo_matrix((vv2,(aa2,cc2)),shape=(m0,N)).tocsr();LSM=SM.T@SM;mu=1e-5
def measures(Y):
 q=assess(Y);d=WG@Y-GT;q['actualSourceContourTargetRMSMm']=float(np.sqrt(np.sum(gm*np.sum(d*d,axis=1))/gm.sum()));d=WR@Y-RT;q['sourceRimRMSMm']=float(np.sqrt(np.mean(np.sum(d*d,axis=1))));return q
# Recompute current numerical chart contact pairs every outer stage.
# This uses current chart binary64 (not exact encoded split); full final
# exact independently encoded all-neighbor audit remains mandatory.
import subprocess
from fractions import Fraction as FR
from functools import lru_cache
exactns={'Q':FR,'Fraction':FR,'np':np}
ss=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(ss[ss.index('def add('):ss.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact-dynamic','exec'),exactns)
classifyQ=exactns['classifyQ'];satns={};ss=Path('research/20261231-2330/direct-close-smooth2330.py').read_text();exec(ss[ss.index('def sat('):ss.index("for k in ['v60DeltMid','v60DeltPost']")],{'np':np},satns);sat=satns['sat']
tmp=G/'dynamic-stage';tmp.mkdir(exist_ok=True);sourceInfo={}
for rg in ranges:
 k=rg['id'];p0=next(x for x in parts if x['k']==k);sel=(cp>=rg['faceStart'])&(cp<rg['faceEnd']);parent0=(cp[sel]-rg['faceStart']).astype(np.int64);atlasRaw=np.fromfile(P/f'{k}-rawAtlas.bin','<f8').reshape(-1,3);assert len(atlasRaw)==len(p0['raw']);sourceInfo[k]=(p0['faces'],atlasRaw,parent0)
stockNeighbors={}
for q in sr['source']:
 k=q['id']
 if k in sourceInfo:continue
 sourcePath=R/'reference'/q['files']['rest']['name'];fPath=R/'reference'/q['files']['faces']['name'];posePath=R/pose['files'][k]['name'];SX=rd(q['files']['rest'],R/'reference','<f4');SF=rd(q['files']['faces'],R/'reference','<u4');SV=rd(pose['files'][k],R,'<f4');stockNeighbors[k]=(SX,SF,SV,posePath,fPath)
def muscleGuide(Y):
 rows=[];ww=[];tt=[];mass=[]
 for k,(X0,F0,W0,data)in recipData.items():
  V0=W0@Y;rawF,rawX,pa=sourceInfo[k];apos=tmp/(k+'.f64');af=tmp/(k+'.u32');(V0*S).astype('<f8').tofile(apos);F0.astype('<u4').tofile(af);lo0=V0.min(0)*S;hi0=V0.max(0)*S
  @lru_cache(None)
  def vtx(i):return tuple(FR.from_float(float(x))for x in V0[i]*S)
  @lru_cache(None)
  def srcA(i):
   x,y,z=map(lambda u:FR.from_float(float(u)),rawX[i]);sf=FR(111,20000);return (-(x+14)*sf,FR(17,10)+(z-1341)*sf,(y+72)*sf+FR(2,25))
  for name,(SX,SF,SV,p0,f0)in stockNeighbors.items():
   if np.any(SV.min(0)>hi0)or np.any(SV.max(0)<lo0):
    rows.append(dict(pair=k+'--'+name,nearWrongSide=0,severity=0.,exactNewParentCount=0,uncertain=0,skippedByBBox=True));continue
   fp=tmp/(k+'--'+name+'.u32');resp=json.loads(subprocess.check_output(['../contact1000/strict-triangle-mixed1600',str(apos),str(af),str(p0),str(f0),str(fp)],text=True));pairs=np.fromfile(fp,'<u4').reshape(-1,2);assert len(pairs)==resp['exactCandidates'];fp.unlink()
   @lru_cache(None)
   def btx(i):return tuple(FR.from_float(float(x))for x in SV[i])
   @lru_cache(None)
   def srcB(i):return tuple(FR.from_float(float(x))for x in SX[i])
   @lru_cache(None)
   def origin(i,j):return classifyQ([srcA(int(v))for v in rawF[i]],[srcB(int(v))for v in SF[j]])[0]
   hits={};un=0
   for i,j in pairs:
    i,j=int(i),int(j);kind,_=classifyQ([vtx(int(v))for v in F0[i]],[btx(int(v))for v in SF[j]])
    if kind=='separated':continue
    if kind=='degenerate':un+=1;continue
    pp=int(pa[i]);ori=origin(pp,j)
    if ori=='degenerate':un+=1;continue
    if ori!='separated':continue
    U=SV[SF[j]].astype(float)/S;A=V0[F0[i]];gap,axis=sat(A,U)
    if gap>1e-8:un+=1;continue
    key=(pp,j);need=max(.05-gap,.05)
    if key not in hits or need>hits[key][0]:hits[key]=(need,i,j,axis,float((U@axis).min()-.05))
   seen={}
   for need,i,j,axis,plane in hits.values():
    key=tuple(np.floor(X0[F0[i]].mean(0)/3).astype(int))
    if key not in seen or need>seen[key][0]:seen[key]=(need,i,j,axis,plane)
   for need,i,j,axis,plane in []:pass
   xg=[];tg=[];wg=[]
   for need,i,j,axis,plane in seen.values():
    ids0=F0[i];source=X0[ids0];V=V0[ids0];d=np.maximum(V@axis-plane,0.0);ok=d>1e-8
    if ok.any():xg.extend(source[ok]);tg.extend(V[ok]-np.minimum(d[ok],2)[:,None]*axis);wg.extend(np.maximum(d[ok],.05))
   if xg:
    mass0=np.array(wg);mass0*=1800./mass0.sum();ww.append(matrix(np.array(xg)));tt.append(np.array(tg));mass.append(mass0)
   rows.append(dict(pair=k+'--'+name,nearWrongSide=len(hits),exactNewParentCount=len(hits),uncertain=un,guideBins=len(seen),severity=float(sum(x[0]**2 for x in hits.values())),maxCorrectionMm=max([x[0]for x in hits.values()]or[0])))
 from scipy.sparse import vstack
 return rows,vstack(ww,format='csr')if ww else coo_matrix((0,N)).tocsr(),np.vstack(tt)if tt else np.empty((0,3)),np.concatenate(mass)if mass else np.empty(0)
def contactScore(b,m):
 return sum(q['severity']/max(q['points'],1)for q in b)+1.5*sum(q['exactNewParentCount'] for q in m)/5000+100*sum(q['uncertain']for q in m)
def solve(Y,wt,WB,TB,wb,WGm,Tm,wm,iters):
 L=K0+.025*LSM+wt*LS+WB.T@diags(wb)@WB+WGm.T@diags(wm)@WGm+diags(np.full(N,mu));rhs=wt*rhsS+WB.T@(wb[:,None]*TB)+WGm.T@(wm[:,None]*Tm)+mu*ref;fac=splu(L[free][:,free].tocsc());fixedTerm=L[free][:,fixed]@ownerRef[fixed];dual=np.zeros((len(ia),3,3));best=Y.copy();bestQ=measures(best);valid=good(bestQ)
 def objective(W0):
  return wt*(float(np.sum(massAll[:,None]*(W@W0-target)**2))+float(np.sum(gm[:,None]*(WG@W0-GT)**2))+float(np.sum(rm[:,None]*(WR@W0-RT)**2)))+np.sum(wb[:,None]*(WB@W0-TB)**2)+np.sum(wm[:,None]*(WGm@W0-Tm)**2)+.025*np.sum((SM@W0)**2)
 cost=objective(best)
 for it in range(1,iters+1):
  A0=J(Y,ia,ib,h);C=projM(A0+dual);tar=(C-dual).transpose(0,2,1).reshape(-1,3)*h;rhs0=np.stack([np.bincount(bb,weights=tar[:,i],minlength=N)-np.bincount(aa,weights=tar[:,i],minlength=N)for i in range(3)],1)+rhs;Y[free]=fac.solve(rhs0[free]-fixedTerm);Y[fixed]=ownerRef[fixed];dual+=J(Y,ia,ib,h)-C
  if it%25==0 or it==1:
   q=measures(Y);sc=objective(Y)
   if (good(q)and (not valid or sc<cost))or(not valid and q['badTets']+q['monoBad']<bestQ['badTets']+bestQ['monoBad']):best=Y.copy();bestQ=q;cost=sc;valid=good(q)
   elif valid and q['badTets']<len(ia)*.04:
    for alp in [.1,.25,.5,.75]:
     u=best+alp*(Y-best);u[fixed]=ownerRef[fixed];r=measures(u);c0=objective(u)
     if good(r)and c0<cost:best=u.copy();bestQ=r;cost=c0
   print('inner',wt,it,'raw bad',q['badTets'],q['monoBad'],'best',bestQ['badTets'],bestQ['monoBad'],'contour',round(bestQ['actualSourceContourTargetRMSMm'],3),flush=True)
  if time.time()-start>cap:break
 return best,bestQ,valid
empty=coo_matrix((0,N)).tocsr();E=np.empty((0,3));e=np.empty(0)
Y,Q0,ok=solve(ref.copy(),0.,empty,E,e,empty,E,e,75);assert ok,'fresh material start did not converge';hist=[];best=None;bestScore=np.inf
for stage,(wt,wbScale,wmScale) in enumerate([(.035,.16,.18),(.045,.25,.28),(.055,.35,.45),(.065,.48,.60)]):
 br0,WB,TB,wb=boneGuide(Y);mr0,WM0,TM,wm=muscleGuide(Y);score0=contactScore(br0,mr0)
 if best is None or score0<bestScore:best=Y.copy();bestScore=score0
 print('outer before',stage,score0,[(q['bone'],q['overP1'])for q in br0],sum(q['nearWrongSide']for q in mr0),flush=True)
 cand,q,valid=solve(Y.copy(),wt,WB,TB,wb*wbScale,WM0,TM,wm*wmScale,75)
 if not valid:print('material candidate rejected',stage,flush=True);break
 br1,_,_,_=boneGuide(cand);mr1,_,_,_=muscleGuide(cand);score1=contactScore(br1,mr1);row=dict(stage=stage,stockWeight=wt,boneWeight=wbScale,muscleWeight=wmScale,beforeBone=br0,afterBone=br1,beforeMuscleGuides=mr0,afterMuscleGuides=mr1,beforeRank=score0,afterRank=score1,material=q,afterMeasure=measures(cand));hist.append(row)
 if score1<bestScore:best=cand.copy();bestScore=score1
 print('outer after',stage,score1,[(q['bone'],q['overP1'])for q in br1],sum(q['nearWrongSide']for q in mr1),flush=True)
 # Within this independently rebuilt solver, material-valid trial can be
 # continued only if joint diagnostic ranking improves; never seed from
 # a separate previously rejected candidate.
 Y=cand.copy() if score1<score0 else best.copy()
 qbest=measures(best);np.savez_compressed(G/(tag+'.npz'),lo=lo,n=n,step=h,field=best,referenceRotation=T,pinScapula=fixedGroups[0],pinHumerus=fixedGroups[1],posteriorFrozenNodes=np.empty(0,int),locallyReleasedPosteriorNodes=np.empty(0,int))
 summary=dict(scope=__doc__,tag=tag,originalTrueOwnerNodes=len(fixed),copiedTemporarySupportNodes=0,visibleGuides=len(GX),sourceNearRimGuides=len(RX),rawBoneSamples=len(XS),sourceSeparatedDirectionalProbes=len(MX),reciprocalGuardSamples=sum(sum(len(q[1])for q in v[3])for v in recipData.values()),stockTargetBoneBefore=before,stockTargetBoneAfter=after,history=hist,bestRank=bestScore,best=qbest,fieldSHA=H(best.tobytes()),releaseReady=False);(G/(tag+'.json')).write_text(json.dumps(summary,indent=2))
 if time.time()-start>cap:break
for *_,M in B:M.close()
print('finished',bestScore,measures(best),flush=True)
