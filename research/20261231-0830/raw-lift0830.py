"""Research-only raw source topology lift on the selected bone-clear rig.
No remeshing or movement of exact source attachment groups. Raw pin vertices
follow their original coarse owner rigidly; virtual original averaged fixed
locations remain in the binding. Surface ARAP and signed component-volume
constraints are not a local material/Jacobian or clinical proof."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from scipy.sparse import csr_matrix,diags
from scipy.sparse.linalg import factorized
from scipy.sparse.csgraph import connected_components
from scipy.spatial.transform import Rotation as R
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest()
D=Path('/tmp/gh-composite-stock0830');P=Path('work0830/results/raw');O=Path('work0830/results/lift');O.mkdir(exist_ok=True)
rd=lambda p,t:np.fromfile(p,t)
r=json.load(open(P/'receipt.json'));bones=json.load(open('work0830/results/composite-input0830.json'))['rows'][0]['bones'];out=[]
for spec in r['rows']:
 k=spec['id']
 if not k.startswith('v60Delt') or (len(sys.argv)>1 and k!=sys.argv[1]):continue
 assert spec.get('materialOK') and spec['sourceExact']
 X=rd(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=rd(P/f'{k}-faces.bin','<u4').reshape(-1,3).astype(np.int64);parent=rd(P/f'{k}-parent.bin','<u4');C=rd(P/f'{k}-coarse64.bin','<f8').reshape(-1,3)/S;CF=rd(D/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);Q=rd(D/f'{k}-p90-a135-ax0-compositeSelected.f32','<f4').reshape(-1,3).astype(float)/S;w=rd(D/'reference'/f'{k}-weights.bin','<f4');owner=np.where(w[parent]==0,1,np.where(w[parent]==1,2,0));pin=owner!=0
 n=len(X);e,ec=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0,return_counts=True);assert (ec==2).all()
 i,j=e.T;rest=X[i]-X[j];L=N(rest);A=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));assert L.min()>0 and A.min()>0
 ce=np.unique(np.sort(CF[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);a,b=ce.T;u=C[a]-C[b];v=Q[a]-Q[b];ww=1/np.maximum(N(u),.25)**2
 cov=np.zeros((len(C),3,3));q=ww[:,None,None]*v[:,:,None]*u[:,None,:];np.add.at(cov,a,q);np.add.at(cov,b,q)
 def polar(cov):
  U,s,Vh=np.linalg.svd(cov);sg=np.linalg.det(U@Vh);U[:,:,2]*=sg[:,None];return U@Vh
 rot=polar(cov);Y0=Q[parent]+np.einsum('nij,nj->ni',rot[parent],X-C[parent])
 expected=np.zeros_like(X)
 virtualErr=[]
 for own,key in [(1,spec['a']),(2,spec['b'])]:
  b0=bones[key];rb=R.from_quat(b0['q']);m=owner==own;expected[m]=rb.apply(X[m]-np.asarray(b0['rest'])/S)+np.asarray(b0['p'])/S;Y0[m]=expected[m]
  ci=np.flatnonzero(w==own-1);c32=rd(D/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;vc=rb.apply(c32[ci]-np.asarray(b0['rest'])/S)+np.asarray(b0['p'])/S
  virtualErr.append({'owner':key,'coarseCount':len(ci),'rawCount':int(m.sum()),'unrepresentedCoarsePins':int(len(np.setdiff1d(ci,parent[m]))),'coarseVirtualTargetErrorMm':float(N(vc-Q[ci]).max(initial=0))})
 assert np.isfinite(Y0).all()
 # Numerical checks use actual binary32 render coordinates and finite exact raw source topology.
 raw32=(X*S).astype('<f4');pins32=(expected*S).astype('<f4');P0=(Y0*S).astype('<f4');P0[pin]=pins32[pin];Y0=P0.astype(float)/S
 # Unit-area orientation test for topology, closed component signed volume.
 ew=1/np.maximum(L,.12)**2
 W=csr_matrix((np.r_[ew,ew],(np.r_[i,j],np.r_[j,i])),shape=(n,n));deg=np.asarray(W.sum(1)).ravel();Lm=diags(deg)-W
 nc,labels=connected_components(W,directed=False);components=[np.flatnonzero(labels==k0)for k0 in range(nc)];fi=[F[labels[F[:,0]]==k0]for k0 in range(nc)]
 assert all((labels[g]==k0).all()for k0,g in enumerate(fi))
 centers=[X[c].mean(0)for c in components]
 def vol(Y,g,c):
  t=Y[g]-c;return np.sum(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])))/6
 vol0=np.array([vol(X,g,c)for g,c in zip(fi,centers)]);print(k,'COMPONENTS',[(len(f),float(v))for f,v in zip(fi,vol0)],flush=True)
 def metrics(V):
  er=N(V[i]-V[j])/L;ar=N(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]))/A;return er,ar
 baseE,baseA=metrics(Y0);baseBad=np.r_[(baseE<.5)|(baseE>2),(baseA<.5)|(baseA>2)];baseG=np.r_[baseE,baseA]
 def assess(Y,tag):
  p=(Y*S).astype('<f4');p[pin]=pins32[pin];V=p.astype(float)/S;e,a=metrics(V);g=np.r_[e,a];bad=(g<.5)|(g>2);loss=np.maximum(.5-g,0)+np.maximum(g-2,0);vv=np.array([vol(V,f,c)for f,c in zip(fi,centers)])
  row={'tag':tag,'edgeBad':int(((e<.5)|(e>2)).sum()),'areaBad':int(((a<.5)|(a>2)).sum()),'newBadFromLift':int((bad&~baseBad).sum()),'worseRatioCount':int(((g<np.minimum(.5,baseG)-1e-5)|(g>np.maximum(2,baseG)+1e-5)).sum()),'shapeLoss':float(loss.sum()),'volumeRatios':[float(v/q) if abs(q)>1e-8 else None for v,q in zip(vv,vol0)],'zeroVolumeComponents':[{'component':z,'triangles':len(fi[z]),'restVolumeMm3':float(q),'posedVolumeMm3':float(vv[z])} for z,q in enumerate(vol0) if abs(q)<=1e-8],'restVolumesMm3':vol0.tolist(),'maxMoveFromLiftMm':float(N(V-Y0).max()),'maxMoveFromCoarseMm':float(N(V-Q[parent]).max()),'pinCount':int(pin.sum()),'pinBytesExact':bool(np.array_equal(p[pin],pins32[pin])),'positionSHA':H(p.tobytes())}
  p.tofile(O/f'{k}-{tag}.f32');print(k,tag,'shape',row['edgeBad']+row['areaBad'],'new',row['newBadFromLift'],'vol',row['volumeRatios'],'move',round(row['maxMoveFromLiftMm'],3),flush=True);return row
 def rotations(V):
  v=V[i]-V[j];cov=np.zeros((n,3,3));q=ew[:,None,None]*v[:,:,None]*rest[:,None,:];np.add.at(cov,i,q);np.add.at(cov,j,q);return polar(cov)
 def rhs(rot):
  v=ew[:,None]*np.einsum('nij,nj->ni',(rot[i]+rot[j])*.5,rest);b=np.zeros((n,3));np.add.at(b,i,v);np.add.at(b,j,-v);return b
 rs=[assess(Y0,'groupLift')]
 free=np.flatnonzero(~pin);fixed=np.flatnonzero(pin)
 # Component volume gradient, translation-invariant for closed oriented components.
 def vg(Y,g,c):
  t=Y[g]-c;v=np.zeros((n,3));np.add.at(v,g[:,0],np.cross(t[:,1],t[:,2])/6);np.add.at(v,g[:,1],np.cross(t[:,2],t[:,0])/6);np.add.at(v,g[:,2],np.cross(t[:,0],t[:,1])/6);return v
 for lam in (.05,.15,.45):
  for useVol in (False,True):
   Y=Y0.copy();p=lam*np.maximum(deg,.01);M=Lm+diags(p);sol=factorized(M[free][:,free].tocsc());B=M[free][:,fixed]@Y0[fixed]
   for it in range(22):
    rot=rotations(Y);b=rhs(rot)+p[:,None]*Y0;Y[free]=np.stack([sol((b[free]-B)[:,a])for a in range(3)],1)
    if useVol:
     # Project on exact closed-surface component volumes with smooth minimal
     # displacement in the same ARAP linear system. Do not use it as a local
     # material volume proof; subsequent bone/self/muscle checks are mandatory.
     for z,(f,c,tar) in enumerate(zip(fi,centers,vol0)):
      if abs(tar)<=1e-8:continue
      for step in range(5):
       vd=tar-vol(Y,f,c)
       if abs(vd)<abs(tar)*1e-6:break
       g=vg(Y,f,c)[free];d=np.stack([sol(g[:,a])for a in range(3)],1);den=np.sum(g*d)
       if den<=1e-18:break
       t=vd/den;Y[free]+=d*t
    Y[pin]=Y0[pin]
   rs.append(assess(Y,f'arap{lam:g}'+('vol' if useVol else '')))
 out.append({'muscle':k,'sourceFaces':len(F),'sourceVertices':n,'components':nc,'originalPinGroups':virtualErr,'restEdge32MinMm':float(N(raw32[i].astype(float)/S-raw32[j].astype(float)/S).min()),'restArea32Min2Mm2':float(N(np.cross((raw32[F[:,1]]-raw32[F[:,0]]).astype(float)/S,(raw32[F[:,2]]-raw32[F[:,0]]).astype(float)/S)).min()),'rows':rs})
 raw32.tofile(O/f'{k}-rest.f32');F.astype('<u4').tofile(O/f'{k}-faces.u32')
 ((O/'receipt.json') if len(sys.argv)==1 else (O/f'receipt-{k}.json')).write_text(json.dumps({'scope':__doc__,'muscles':out,'releaseReady':False},indent=2))
