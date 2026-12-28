"""Cross-specimen diagnostic only. Public dissection-derived footprint surfaces,
van Beesel, Melillo, Vereecke 2025, DOI 10.1111/joa.14199; data v2 DOI
10.5281/zenodo.14063538, CC BY 4.0. BodyParts3D source pinned upstream Git
2c83c698788cff57f6317bddcf712e7acfbea7d8, CC BY-SA 2.1 JP.
No raw donor data saved to repository; no bone/attachment/production change.
"""
import hashlib,io,itertools,json,pathlib,zipfile
import numpy as np
from scipy.spatial import cKDTree
import trimesh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
Z=pathlib.Path('/tmp/v077-shoulder-36/MeshFiles.zip')
OUT=pathlib.Path('test-results/v077-human-footprint-compare-0400');OUT.mkdir(parents=True,exist_ok=True)
assert hashlib.md5(Z.read_bytes()).hexdigest()=='33d585f34d76ece5bd90cd36f7f2a237'
R={'source':'https://doi.org/10.5281/zenodo.14063538','article':'https://doi.org/10.1111/joa.14199','license':'CC BY 4.0','archiveSha256':hashlib.sha256(Z.read_bytes()).hexdigest(),'atlasCommit':'2c83c698788cff57f6317bddcf712e7acfbea7d8','scope':'cross-specimen bone-only similarity, held-out surface diagnostics; no new attachment definition','sourceHashes':{},'boneFits':{},'footprints':{},'complete':False}
assert R['archiveSha256']=='1a48a1aa181694b2c42f85549c0e3323da867d3793fee3273a63215551cfc8b7'
def save(): (OUT/'receipt.json').write_text(json.dumps(R,indent=2,ensure_ascii=False))
def mesh_bytes(b,fmt):
 if fmt=='obj':
  # Read positions and indexed triangles exactly, independent of the OBJ
  # texture/normal-index expansion performed by a general-purpose loader.
  vv=[];ff=[]
  for l in b.splitlines():
   if l.startswith(b'v '):vv.append([float(x) for x in l.split()[1:4]])
   elif l.startswith(b'f '):
    ids=[int(x.split(b'/')[0]) for x in l.split()[1:]]
    assert len(ids)==3 and all(x!=0 for x in ids)
    ff.append([x-1 if x>0 else len(vv)+x for x in ids])
  m=trimesh.Trimesh(vertices=np.asarray(vv,dtype=np.float64),faces=np.asarray(ff,dtype=np.int64),process=False)
 else:m=trimesh.load(io.BytesIO(b),file_type=fmt,process=False,maintain_order=True)
 assert isinstance(m,trimesh.Trimesh) and len(m.faces)>0 and np.isfinite(m.vertices).all()
 return m
def donor(name):
 p='36-Homo-sapiens/'+name
 b=z.read(p);m=mesh_bytes(b,'obj');R['sourceHashes'][p]=hashlib.sha256(b).hexdigest();return m
ATLAS={'scapula':('FMA13395','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b'),'humerus':('FMA23130','6e26ad2b9794b136000abe2cc0b54cade989b943214e2149732cc2db2e337dce'),'subscap':('FMA13414','2b0b24b442920a5a868367a2fa6096af62b0cf1a81ab78f18f833c00c4882e4b')}
def atlas(name):
 id,sha=ATLAS[name];b=(pathlib.Path('/tmp/v077-shoulder-36')/(id+'.stl')).read_bytes();assert hashlib.sha256(b).hexdigest()==sha;R['sourceHashes'][id]=sha;return mesh_bytes(b,'stl')
def samples(m,n,seed):
 rng=np.random.default_rng(seed);a=m.area_faces;idx=rng.choice(len(a),size=n,p=a/a.sum());tri=m.triangles[idx];u=rng.random((n,2));mask=u.sum(axis=1)>1;u[mask]=1-u[mask]
 return tri[:,0]+(tri[:,1]-tri[:,0])*u[:,0,None]+(tri[:,2]-tri[:,0])*u[:,1,None]
def pca(x):
 u=np.linalg.eigh(np.cov(x.T))[1][:,::-1]
 if np.linalg.det(u)<0:u[:,2]*=-1
 return u
def sim(x,y,det,scale=True):
 xc=x.mean(0);yc=y.mean(0);a=x-xc;b=y-yc;u,s,vh=np.linalg.svd(a.T@b);d=np.eye(3);d[-1,-1]=det*np.linalg.det(vh.T@u.T);rot=vh.T@d@u.T
 sc=float((s*np.diag(d)).sum()/np.sum(a*a)) if scale else 1.;t=yc-sc*(rot@xc);return sc,rot,t
def apply(p,T):s,r,t=T;return s*(p@r.T)+t
def metrics(ds):
 ds=np.asarray(ds);return {'n':len(ds),'rms':float(np.sqrt(np.mean(ds*ds))),'median':float(np.median(ds)),'p95':float(np.quantile(ds,.95)),'max':float(ds.max())}
def serialize(T):s,r,t=T;return {'scale':s,'rotation':r.tolist(),'translation':t.tolist(),'det':float(np.linalg.det(r))}
def fit(src,dst):
 x=samples(src,4000,101);y=samples(dst,4000,102);xc=x.mean(0);yc=y.mean(0);px=pca(x);py=pca(y);ts=cKDTree(y);T0=[]
 base=np.sqrt(np.sum((y-yc)**2)/np.sum((x-xc)**2))
 for perm in itertools.permutations(range(3)):
  for signs in itertools.product([-1.,1.],repeat=3):
   o=np.zeros((3,3));o[np.arange(3),list(perm)]=signs;rot=py@o@px.T;det=1 if np.linalg.det(rot)>0 else -1;t=yc-base*(rot@xc);T=(float(base),rot,t)
   for j in range(30):
    xx=apply(x,T);d1,i1=ts.query(xx);d2,i2=cKDTree(xx).query(y);m1=d1<=np.quantile(d1,.85);m2=d2<=np.quantile(d2,.85)
    T=sim(np.concatenate((x[m1],x[i2[m2]])),np.concatenate((y[i1[m1]],y[m2])),det)
   xx=apply(x,T);a=ts.query(xx)[0];b=cKDTree(xx).query(y)[0];score=float(np.sqrt(np.mean(np.r_[a,b]**2)))
   T0.append((score,det,T))
 T0.sort(key=lambda z:z[0]);ret={}
 # Held out sample-to-nearest-triangle distances to the actual meshes.
 xh=samples(src,1200,901);yh=samples(dst,1200,902)
 for sign in [1,-1]:
  score,_,T=next(row for row in T0 if row[1]==sign);sc,rot,trans=T
  p=apply(xh,T);q=(yh-trans)@rot/sc
  a=nearest_mesh(dst,p);b=nearest_mesh(src,q)*sc
  ret[sign]=(T,{'trainingPointRms':score,'heldOutSrcToDst':metrics(a),'heldOutDstToSrc':metrics(b),'heldOutBoth':metrics(np.r_[a,b]),'transform':serialize(T),'nextTrainingScores':[float(k[0]) for k in T0 if k[1]==sign][:4]})
 best=min(ret,key=lambda k:ret[k][1]['heldOutBoth']['rms'])
 return ret,best
def rigid_correspondence(a,b):
 # Identical donor humerus export has reindexed vertices and faces. Do not
 # use array position as a correspondence. All-vertex PCA and rigid transforms
 # only; confirm unique matching and independent nearest-triangle distances.
 assert a.vertices.shape==b.vertices.shape and a.faces.shape==b.faces.shape
 aa=np.asarray(a.vertices);bb=np.asarray(b.vertices);pa=pca(aa);pb=pca(bb);ac=aa.mean(0);bc=bb.mean(0);tree=cKDTree(bb);rows=[]
 for perm in itertools.permutations(range(3)):
  for signs in itertools.product([-1.,1.],repeat=3):
   o=np.zeros((3,3));o[np.arange(3),list(perm)]=signs;rot=pb@o@pa.T
   if np.linalg.det(rot)<0:continue
   T=(1.,rot,bc-rot@ac);d,idx=tree.query(apply(aa[::31],T));rows.append((float(np.sqrt(np.mean(d*d))),T))
 rows.sort(key=lambda x:x[0]);T=rows[0][1]
 # Refine rigidly with explicit spatial correspondences rather than row order.
 for j in range(8):
  x=aa[::11];d,idx=tree.query(apply(x,T));assert np.isfinite(d).all()
  T=sim(x,bb[idx],1,False)
 s1,r1,t1=T;mapA=apply(aa,T);e,idx=tree.query(mapA);reverse=cKDTree(mapA).query(bb)[0]
 d={'orderedFacesEqual':bool(np.array_equal(a.faces,b.faces)),'uniqueMappedVertices':int(len(np.unique(idx))),'pcaStartRms':rows[0][0],**metrics(np.r_[e,reverse])}
 heldA=samples(a,1000,401);heldB=samples(b,1000,402)
 d['heldSrcToDst']=metrics(nearest_mesh(b,apply(heldA,T)));d['heldDstToSrc']=metrics(nearest_mesh(a,(heldB-t1)@r1))
 print('SAME_DONOR_RIGID',json.dumps(d),flush=True)
 assert max(d['max'],d['heldSrcToDst']['max'],d['heldDstToSrc']['max'])<.02,('rigid identity tolerance failed',d)
 return T,d
def nearest_mesh(m,pts):
 # Avoid a large temporary triangle candidate array for the full dense donor bones.
 return np.concatenate([trimesh.proximity.closest_point(m,p)[1] for p in np.array_split(pts,max(1,int(np.ceil(len(pts)/100))))])
def area(mm):return float(mm.area)
try:
 with zipfile.ZipFile(Z) as z:
  ds=donor('Scapula.obj');dh=donor('Humerus_SupraInfraTerMin.obj');dsub=donor('Humerus_subscap.obj');dmajor=donor('Humerus_TerMaj.obj')
  bs=atlas('scapula');bh=atlas('humerus');sub=atlas('subscap')
  Ts,errS=rigid_correspondence(dsub,dh);Tm,errM=rigid_correspondence(dmajor,dh)
  R['sameDonorHumerusAlignment']={'subscapToCommon':{'transform':serialize(Ts),'error':errS},'teresMajorToCommon':{'transform':serialize(Tm),'error':errM}}
  assert errS['max']<.02 and errM['max']<.02,'same donor humerus not exact rigid match'
  transforms={}
  for name,x,y in [('scapula',ds,bs),('humerus',dh,bh)]:
   print('FIT',name,flush=True);res,best=fit(x,y);R['boneFits'][name]={'proper':res[1][1],'mirrored':res[-1][1],'bestDet':best,'note':'48 PCA hypotheses, 30 trimmed bidirectional iterations, independent exact nearest-triangle held-out sample distances; side/shape uncertainty remains'}
   transforms[name]=res[best][0];save()
  combos=[
  ('supraspinatus','Supraspin_Scapula.obj','Supraspin_Humerus.obj','Humerus_SupraInfraTerMin.obj','Supraspinatus.obj',None),
  ('infraspinatus','Infraspin_Scapula.obj','Infraspin_Humerus.obj','Humerus_SupraInfraTerMin.obj','Infraspinatus.obj',None),
  ('subscapularis','Subscapularis_scapula.obj','Subscapularis_humerus.obj','Humerus_subscap.obj','Subscapularis.obj',Ts),
  ('teres_minor','TerMin_Scapula.obj','TeresMin_Humerus.obj','Humerus_SupraInfraTerMin.obj','TeresMinor.obj',None),
  ('teres_major','TeresMajor_Scapula.obj','TeresMajor_Humerus.obj','Humerus_TerMaj.obj','TeresMajor.obj',Tm)]
  render={}
  for name,origin,insert,bonename,muscle,back in combos:
   os=donor(origin);ins=donor(insert);m=donor(muscle);o=samples(os,1000,115);i=samples(ins,1000,116)
   sourceH={'Humerus_subscap.obj':dsub,'Humerus_TerMaj.obj':dmajor,'Humerus_SupraInfraTerMin.obj':dh}[bonename]
   donorO=nearest_mesh(ds,o);donorI=nearest_mesh(sourceH,i)
   actualO=apply(o,transforms['scapula']);actualI=apply(apply(i,back) if back is not None else i,transforms['humerus'])
   rec={'donorOriginAreaMm2':area(os),'donorInsertionAreaMm2':area(ins),'donorReconstructedVolumeMm3':float(abs(m.volume)),'donorMeshWatertight':bool(m.is_watertight),'originOnDonorBone':metrics(donorO),'insertionOnDonorBone':metrics(donorI),'mappedOriginToAtlasBone':metrics(nearest_mesh(bs,actualO)),'mappedInsertionToAtlasBone':metrics(nearest_mesh(bh,actualI))}
   if name=='subscapularis':
    rec['mappedOriginToRawAtlasSubscap']=metrics(nearest_mesh(sub,actualO));rec['mappedInsertionToRawAtlasSubscap']=metrics(nearest_mesh(sub,actualI))
   R['footprints'][name]=rec;render[name]=(actualO,actualI);print('FOOTPRINT',name,json.dumps(rec),flush=True);save()
  fig=plt.figure(figsize=(12,7));colors=plt.cm.tab10(np.linspace(0,1,len(render)))
  for j,(name,bone) in enumerate([('scapula',bs),('humerus',bh)]):
   ax=fig.add_subplot(1,2,j+1,projection='3d');b=samples(bone,12000,301+j);ax.scatter(*b.T,c='#9da8b1',s=.7,alpha=.16)
   for color,(muscle,pair) in zip(colors,render.items()):ax.scatter(*pair[j].T,s=3,c=[color],alpha=.75,label=muscle)
   ax.set_box_aspect(np.ptp(b,axis=0));ax.view_init(elev=16,azim=-68 if j==0 else -23);ax.set_title(name+' | independent donor footprints mapped, not new pins');ax.set_xlabel('atlas x (mm)');ax.set_ylabel('atlas y (mm)');ax.set_zlabel('atlas z (mm)')
  handles,labels=fig.axes[0].get_legend_handles_labels();fig.legend(handles,labels,loc='lower center',ncol=5);fig.suptitle('Cross-specimen bone-only similarity; attachment footprints from van Beesel et al. 2025 (CC BY 4.0)\nBodyParts3D reference bones CC BY-SA 2.1 JP; research comparison only')
  fig.savefig(OUT/'footprint-review.jpg',dpi=130,bbox_inches='tight');plt.close(fig)
  R['complete']=True;save();print('SUMMARY',json.dumps(R,ensure_ascii=False),flush=True)
finally:save()
