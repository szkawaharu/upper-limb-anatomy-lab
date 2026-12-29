"""Feasibility of conforming tetra material for labelled principal pectoralis
union with every original principal hard support retained as a boundary or
interior point. Original minor components/labels remain untouched. A positive
rest material mesh alone is not physical pose acceptance.
"""
from pathlib import Path as P
import numpy as np,json,hashlib
from scipy.spatial import cKDTree
R=P('research');O=P('test-results/v077-pec-union-cell-class1400');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
A=folder('pecraw1130');U=folder('unionlabel1330');ref=U/'union-labelled-principal-diagnostic.npz';r=json.load(open(U/'receipt.json'));assert H(ref.read_bytes())==r['union']['labelledSHA'];q=np.load(ref);V=q['positionsMm'];F=q['faces'].astype(int);regions=q['region'];parent=q['originalFace']
names=['v60PecStern','v60PecAbd','v60PecClav'];allFixed=[];flags=[];sourceIDs=[]
for k in names:
 q0=np.load(A/k/'source-raw-and-lift.npz')
 if k=='v60PecAbd':major=np.arange(len(q0['positionsMm']))
 else:major=np.load(next(P('/tmp/'+('stern'if k=='v60PecStern'else'clav')+'-tets1130').rglob('quality-exact-tets.npz')))['rawMajorIndices']
 p0=q0['rawFixed0'][major];p1=q0['rawFixed1'][major];fix=p0|p1;allFixed.extend(q0['positionsMm'][major][fix]);flags.extend(np.where(p1[fix],1,0));sourceIDs.extend([(k,int(j))for j in major[fix]])
X=np.array(allFixed);flags=np.array(flags);T,first,inv=np.unique(X,axis=0,return_index=True,return_inverse=True);flag=flags[first];assert np.array_equal(flag[inv],flags)
tree=cKDTree(V);d,idx=tree.query(T);boundary=d==0;inside=T[~boundary]
tri=V[F]
def winding(p):
 a,b,c=(tri-p).transpose(1,0,2);na=np.linalg.norm(a,axis=1);nb=np.linalg.norm(b,axis=1);nc=np.linalg.norm(c,axis=1);num=np.einsum('ij,ij->i',a,np.cross(b,c));den=na*nb*nc+np.einsum('ij,ij->i',a,b)*nc+np.einsum('ij,ij->i',b,c)*na+np.einsum('ij,ij->i',c,a)*nb
 return float(np.arctan2(num,den).sum()/(2*np.pi))
wi=np.array([winding(p)for p in inside]);good=np.abs(wi-1)<1e-4
pinInfo={'totalPrincipalPinCopies':len(X),'unique':len(T),'exactBoundary':int(boundary.sum()),'nonBoundary':len(inside),'windingInside':int(good.sum()),'other':int((~good).sum())}
print('UNION_TET_PINS',json.dumps(pinInfo),flush=True)
if not good.all(): (O/'receipt.json').write_text(json.dumps({'pinInfo':pinInfo,'releaseReady':False},indent=2));raise SystemExit(0)

# No vertex or face coordinates are moved. A duplicated coordinate is measured,
# not welded or removed. Any different output boundary is an explicit rejection.
import tempfile,subprocess,time
from collections import Counter
H=lambda b:hashlib.sha256(b).hexdigest()
def quant(x):
 return [float(y) for y in np.quantile(x,[0,.001,.01,.05,.5,.95,.99,1])] if len(x) else []
U0,ii,back,counts=np.unique(V,axis=0,return_index=True,return_inverse=True,return_counts=True)
eu=cKDTree(U0).query(U0,k=2)[0][:,1];nn=cKDTree(V).query(V,k=2)[0][:,1]
G=back[F];deg=(G[:,0]==G[:,1])|(G[:,0]==G[:,2])|(G[:,1]==G[:,2])
area=np.linalg.norm(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]),axis=1)/2
edges=np.sort(G[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1)
_,ec=np.unique(edges,axis=0,return_counts=True)
pairs=cKDTree(U0).query_pairs(1e-4,output_type='ndarray')
pd=np.linalg.norm(U0[pairs[:,0]]-U0[pairs[:,1]],axis=1)
inputStats={'vertices':len(V),'exactUnique':len(U0),'duplicateVertexCopies':int((counts-1).sum()),'degenerateFacesExactCoordinates':int(deg.sum()),'zeroAreaFaces':int((area==0).sum()),'faceAreaQuantiles':quant(area),'distinctNearestMm':quant(eu),'coincidentIndexNearestMm':quant(nn),'exactCoordinateEdgesCountHistogram':dict(Counter(int(x)for x in ec)),'nearDistinctPairCounts':{str(t):int((pd<=t).sum()) for t in [1e-12,1e-10,1e-8,1e-6,1e-4]}}
print('INPUT_GEOMETRY',json.dumps(inputStats),flush=True)

# Exact coordinate aliasing is a material index representation only. Preserve
# every original labelled surface triangle and every coordinate bit-for-bit.
V_original=V.copy();F_original=F.copy();sourceVertexAlias=back.copy()
assert np.array_equal(U0[sourceVertexAlias],V_original)
assert np.array_equal(U0[G],V_original[F_original])
assert not deg.any() and not (area==0).any() and np.all(ec==2)
assert len(np.unique(np.sort(G,axis=1),axis=0))==len(G)
V=U0.copy();F=G.copy()
# every original vertex remains recoverable through explicit alias; no near-point
# merging and all label/face rows retained.
assert np.array_equal(V[F],V_original[F_original])
print('EXACT_ALIAS',json.dumps({'originalVertexRows':len(V_original),'uniqueMaterialVertices':len(V),'identicalFaceCoordinates':True,'allLabelRows':len(F),'maxMovedMm':0.0}),flush=True)
tg=(R/'pec_stern_constrained_tets1130.py').read_text();tg=tg[:tg.index('delta=json.loads')]
exec(compile(tg,'original tetra helper','exec'))
O=P('test-results/v077-pec-union-cell-class1400');O.mkdir(parents=True,exist_ok=True)

# Investigate whether the exact boundary contains negatively oriented inner
# components. TetGen requires a hole marker to carve a closed cavity; a marker
# is permitted ONLY if source orientation and independent winding identify void.
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
eg=F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2)
adj=coo_matrix((np.ones(len(eg)),(eg[:,0],eg[:,1])),shape=(len(V),len(V))).tocsr()
nc,labels=connected_components(adj,directed=False);assert np.all(labels[F]==labels[F[:,0],None]);fl=labels[F[:,0]]
def wind_tri(P,tri):
 a,b,c=(tri-P).transpose(1,0,2);na=np.linalg.norm(a,axis=1);nb=np.linalg.norm(b,axis=1);nc=np.linalg.norm(c,axis=1);num=np.einsum('ij,ij->i',a,np.cross(b,c));den=na*nb*nc+np.einsum('ij,ij->i',a,b)*nc+np.einsum('ij,ij->i',b,c)*na+np.einsum('ij,ij->i',c,a)*nb
 return float(np.arctan2(num,den).sum()/(2*np.pi))
holes=[];componentRows=[]
for k in range(nc):
 idx=np.flatnonzero(fl==k);faceK=F[idx];triK=V[faceK];a,b,c=triK.transpose(1,0,2);normal=np.cross(b-a,c-a);areaK=np.linalg.norm(normal,axis=1)/2
 origin=triK.reshape(-1,3).mean(0);triT=triK-origin;sv=float(np.einsum('ij,ij->i',triT[:,0],np.cross(triT[:,1],triT[:,2])).sum()/6)
 row={'component':k,'vertices':int((labels==k).sum()),'faces':len(idx),'signedVolumeMm3':sv,'regionCounts':{str(int(z)):int((regions[idx]==z).sum()) for z in np.unique(regions[idx])}}
 if sv<0:
  # A negative shell bounds void on its opposite winding side. Check
  # candidate from largest faces, with offset smaller than face scale.
  for j in np.argsort(areaK)[-20:][::-1]:
   p=triK[j].mean(0);n=normal[j]/np.linalg.norm(normal[j])
   for delta in [.0001,.001,.01,.05,.1]:
    x=p+n*delta;w0=wind_tri(x,triK);wAll=wind_tri(x,V[F])
    if abs(w0+1)<1e-5 and abs(wAll)<1e-5:
     holes.append(x);row['holeWitnessMm']=x.tolist();row['componentWinding']=w0;row['fullWinding']=wAll;break
   if 'holeWitnessMm'in row:break
 componentRows.append(row)
print('UNION_COMPONENTS',json.dumps({'components':componentRows,'verifiedHoles':len(holes)}),flush=True)
def write_with_holes(poly,V,F,holes):
 with poly.open('w')as f:
  f.write(f'{len(V)} 3 0 0\n')
  for j,v in enumerate(V,1):f.write(f'{j} {v[0]:.17g} {v[1]:.17g} {v[2]:.17g}\n')
  f.write(f'{len(F)} 0\n')
  for t in F+1:f.write(f'1 0\n3 {t[0]} {t[1]} {t[2]}\n')
  f.write(f'{len(holes)}\n')
  for j,h in enumerate(holes,1):f.write(f'{j} {h[0]:.17g} {h[1]:.17g} {h[2]:.17g}\n')
  f.write('0\n')
def check(kind,opts,withHoles):
 with tempfile.TemporaryDirectory() as td:
  D=P(td);poly=D/'union.poly';write_with_holes(poly,np.vstack([V,inside]),F,holes if withHoles else []);assert len(poly.read_text().splitlines())==1+len(V)+len(inside)+1+2*len(F)+1+(len(holes)if withHoles else 0)+1
  t=time.monotonic()
  try:
   run=subprocess.run(['tetgen',opts,poly.name],cwd=D,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=140)
   log=run.stdout
  except subprocess.TimeoutExpired as e:
   text=e.stdout or b'';text=text.decode(errors='replace')if isinstance(text,bytes)else text
   (O/(kind+'.log')).write_text(text)
   return {'kind':kind,'options':opts,'timeout':True,'seconds':time.monotonic()-t}
  (O/(kind+'.log')).write_text(log)
  result={'kind':kind,'options':opts,'returnCode':run.returncode,'seconds':time.monotonic()-t}
  if run.returncode or not (D/'union.1.node').is_file():return {**result,'success':False,'tail':log[-2500:]}
  nd=read_table(D/'union.1.node',4);el=read_table(D/'union.1.ele',5)
  W=nd[:,1:];ids=nd[:,0].astype(int);idmap={int(x):i for i,x in enumerate(ids)}
  E=np.array([[idmap[int(v)]for v in row[1:]]for row in el],int)
  md,ix=cKDTree(W).query(V);d1,pin=cKDTree(W).query(T);seed=d1[~boundary]
  faces=np.sort(E[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1)
  B,C=np.unique(faces,axis=0,return_counts=True);B=B[C==1]
  E0=np.sort(ix[F],axis=1)
  bf=set(map(tuple,B));exp=set(map(tuple,E0));hit=np.array([tuple(x)in bf for x in E0]);coll=len(ix)-len(set(ix.tolist()))
  bad=F[~hit];miss=sorted(exp-bf);inMesh={tuple(x):int(c) for x,c in zip(np.unique(faces,axis=0),C)};missingHistogram=dict(Counter(inMesh.get(x,0) for x in miss));byComponent={str(k):{'sourceFaces':int((fl==k).sum()),'lost':int(((fl==k)&~hit).sum())} for k in range(nc)}
  de,mat=det(W,E);av=abs(de)/6;sv=volume(V,F);cond=np.linalg.cond(mat)
  ok=bool(np.array_equal(W[ix],V)and coll==0 and len(B)==len(F)and len(exp)==len(F)and hit.all()and C.max()<=2 and np.array_equal(W[pin],T)and (av>1e-12).all()and abs(av.sum()/abs(sv)-1)<1e-6)
  result.update({'success':ok,'vertices':len(W),'elements':len(E),'exactPinCoordinate':bool(np.array_equal(W[pin],T)),'exactBoundaryCoordinate':bool(np.array_equal(W[ix],V)),'sourcePointMappingCollision':coll,'sourceOriginalRowsRecoverable':bool(np.array_equal(W[ix][sourceVertexAlias],V_original)),'maxBoundaryErrMm':float(md.max()),'maxPinErrMm':float(d1.max()),'boundaryFaces':len(B),'originalFacesRetained':int(hit.sum()),'originalFaceRows':len(F),'missingUniqueExpectedFaces':len(miss),'missingFaceTetIncidence':missingHistogram,'componentLost':byComponent,'holesUsed':len(holes)if withHoles else 0,'newBoundaryFaces':len(bf-exp),'lostByRegion':{str(int(k)):int(np.count_nonzero((regions==k)&~hit)) for k in np.unique(regions)},'nonmanifoldTetFaceCount':int((C>2).sum()),'zeroOrTooSmallRestVolume':int((av<=1e-12).sum()),'volumeRatio':float(av.sum()/abs(sv)),'tetVolumeQuantiles':quant(av),'conditionQuantiles':quant(cond),'conditionAbove1e4':int((cond>1e4).sum())})

  # Distinguish the source faces that truly went missing from original faces
  # retained as internal tetrahedron faces. Cut tet adjacency only at existing
  # exact source facets; classify each resulting group independently by winding.
  FF=np.sort(E[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1)
  fU,fInv,fC=np.unique(FF,axis=0,return_inverse=True,return_counts=True)
  own=np.repeat(np.arange(len(E)),4);order=np.argsort(fInv,kind='stable');off=np.r_[0,np.cumsum(fC)]
  sourceFace=np.array([tuple(f)in exp for f in fU],bool)
  civ=np.flatnonzero((fC==2)&~sourceFace)
  t0=own[order[off[civ]]];t1=own[order[off[civ]+1]]
  adj=coo_matrix((np.ones(len(t0)),(t0,t1)),shape=(len(E),len(E))).tocsr()
  cc,lab=connected_components(adj,directed=False);cent=W[E].mean(1)
  rng=np.random.default_rng(1400);componentAudit=[];keep=np.ones(len(E),bool)
  fullTri=V[F]
  for k in range(cc):
   I=np.flatnonzero(lab==k);largest=I[np.argsort(av[I])[-min(4,len(I)):]];smallest=I[np.argsort(av[I])[:min(4,len(I))]];random=rng.choice(I,min(6,len(I)),replace=False)
   ii=np.unique(np.r_[largest,smallest,random]);ww=np.array([wind_tri(cent[j],fullTri)for j in ii])
   zero=np.abs(ww)<1e-5;one=np.abs(ww-1)<1e-5
   # A numerical carving candidate only, no implicit acceptance. If a sampled
   # connected component is mixed, leave it intact; never remove material.
   if zero.all():keep[I]=False
   componentAudit.append({'component':k,'tets':len(I),'volumeMm3':float(av[I].sum()),'samples':len(ii),'voidSamples':int(zero.sum()),'solidSamples':int(one.sum()),'minWinding':float(ww.min()),'maxWinding':float(ww.max()),'carveCandidate':bool(zero.all())})
  E1=E[keep];f1=np.sort(E1[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1);u1,c1=np.unique(f1,axis=0,return_counts=True);b1=set(map(tuple,u1[c1==1]))
  newMiss=exp-b1
  result['adjacencyAudit']={'components':componentAudit,'removedTets':int((~keep).sum()),'removedVolumeMm3':float(av[~keep].sum()),'afterBoundaryFaces':len(b1),'afterMissing':len(newMiss),'afterNew':len(b1-exp),'afterVolumeRatio':float(av[keep].sum()/abs(sv)),'afterSmall':int((av[keep]<=1e-12).sum()),'fixedNodesAllStillUsed':bool(np.isin(pin,np.unique(E1)).all()),'allOriginalBoundaryNodesStillUsed':bool(np.isin(ix,np.unique(E1)).all())}
  print('CELL_CLASS_SUMMARY',json.dumps({'kind':kind,'components':cc,'voidGroups':sum(x['carveCandidate']for x in componentAudit),'mixedGroups':sum(x['voidSamples']>0 and x['solidSamples']>0 for x in componentAudit),**{k:v for k,v in result['adjacencyAudit'].items()if k!='components'}}),flush=True)
  # Independently inspect winding immediately on both sides of all 8 absent
  # source facets and a reproducible sample of retained-but-internal facets.
  inds=np.flatnonzero(~hit);mapInc={tuple(f):int(c) for f,c in zip(fU,fC)}
  absent=np.array([i for i in inds if mapInc.get(tuple(E0[i]),0)==0],int)
  insideFaces=np.array([i for i in inds if mapInc.get(tuple(E0[i]),0)==2],int)
  choose=np.unique(np.r_[absent,rng.choice(insideFaces,min(48,len(insideFaces)),replace=False)]).astype(int)
  fw=[]
  for i in choose:
   t=V[F[i]];n=np.cross(t[1]-t[0],t[2]-t[0]);n=n/np.linalg.norm(n);p=t.mean(0)
   w=[{'epsMm':eps,'plus':wind_tri(p+n*eps,fullTri),'minus':wind_tri(p-n*eps,fullTri)}for eps in [1e-7,1e-5,1e-3]]
   fw.append({'face':int(i),'component':int(fl[i]),'region':int(regions[i]),'parentFace':int(parent[i]),'incidence':mapInc.get(tuple(E0[i]),0),'areaMm2':float(area[i]),'winding':w})
  result['missingFaceWinding']=fw
  print('MISSING_FACE_WINDING',json.dumps({'absent':int(len(absent)),'sampledInternal':int(len(choose)-len(absent)),'absentDetails':[z for z in fw if z['incidence']==0],'smallEpsExpectedJump':sum(abs(z['winding'][0]['plus'])<1e-5 and abs(z['winding'][0]['minus']-1)<1e-5 for z in fw)}),flush=True)
  # All original source arrays/labels preserved. Save derived diagnostic tets
  # only for independent inspection, not product use.
  pd=O/(kind+'-cell-diagnostic.npz');np.savez_compressed(pd,nodesMm=W,elements=E,keepCandidate=keep,sourceVertexIndices=ix,originalFaces=F,sourceFaceRegion=regions,parentFace=parent,sourceVertexAlias=sourceVertexAlias,originalPinIndices=pin,missingFaceIndices=inds);result['diagnosticMeshSha']=H(pd.read_bytes())
  if len(bad):
   result['lostFaceAreaMm2Quantiles']=quant(area[~hit])
   result['lostFaceWithExactDuplicateCoordinate']=int(deg[~hit].sum())
  if ok:
   E[de<0]=E[de<0][:,[1,0,2,3]];de,_=det(W,E);assert (de>0).all()
   f=O/(kind+'-union-material.npz');np.savez_compressed(f,nodesMm=W,elements=E,boundaryIndices=ix,restVolume=de/6,unionFaces=F,region=regions,originalFace=parent,uniquePinIndices=pin,pinFlag=flag,originalPinMap=inv,sourceVertexAlias=sourceVertexAlias,sourceOriginalFaces=F_original);result['meshSha']=H(f.read_bytes())
  return result
# -M is documented to disable merging of coplanar facets / very close vertices.
# -T changes TetGen's geometric tolerance; independent output tests unchanged.
out=[]
plans=[('-pYMT1e-12q1.4V','verifiedHolesQuality',True)]if len(holes)>0 and len(holes)==sum(z['signedVolumeMm3']<0 for z in componentRows) else []
for opts,kind,use in plans:
 a=check(kind,opts,use);print('ALIAS_TET_OPTION',json.dumps(a),flush=True);out.append(a)
 (O/'receipt.json').write_text(json.dumps({'inputStats':inputStats,'pinInfo':pinInfo,'components':componentRows,'runs':out,'scope':'research, no product changes; boundary and original pins exact only if independent success','releaseReady':False},indent=2))
