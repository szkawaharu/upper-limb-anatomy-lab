"""Orthographic CPU front-layer/source-ray attribution of persistent
shoulder exposure on actual WebKit 135/171 frames. Bone and stock 17
muscles use immutable atlas/verified CPU source; upper uses exact
candidate bytes. Match actual beige proxy, then compare neutral
bone-local rays for all 17 source muscles. A ray intersection is not
an anatomical coverage mandate. No release/real-device claim."""
from pathlib import Path
s=Path('research/20261231-0330/shoulder-source0330.py').read_text().split('roi=(320,155,450,235)')[0]
s=s.replace("D=Path('work0330');R=Path('/tmp/stock-trap0330');A=D/'payload';OUT=D/'results';IMG=Path('work0300/actual-coupled')","D=Path('../grid1400');R=Path('/tmp/stock-component1000');A=D/'trap';OUT=Path('../high-actual');IMG=OUT")
s=s.replace("json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1])","json.load(open('research/20261231-0330/atlas-receipt0330.json'))")
exec(compile(s,'high-layer-source','exec'))
import ctypes as ct,subprocess
so=Path('/tmp/fast-raster1830.so')
subprocess.run(['g++','-std=c++17','-O3','-shared','-fPIC','-o',str(so),'research/20261231-1730/fast-raster1730.cpp'],check=True)
lib=ct.CDLL(str(so));fptr=lib.raster;p=ct.c_void_p;fptr.argtypes=[p,p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,p,p,p];fptr.restype=None
def fast(V,F,roi,c):
 v=np.ascontiguousarray(project(V,c),dtype='<f8');f=np.ascontiguousarray(F,dtype='<u4');x0,y0,x1,y1=roi;w=x1-x0;h=y1-y0;d=np.empty((h,w),'<f8');i=np.empty((h,w),'<i4');b=np.empty((h,w,3),'<f8')
 fptr(v.ctypes.data,f.ctypes.data,len(f),x0,y0,w,h,d.ctypes.data,i.ctypes.data,b.ctypes.data)
 return i,d,b
# Compare exact same CPU triangle raster on a small bone crop independent implementation.
c=rr['frames'][6]['camera'];rg=rr['frames'][6]['bones'];v,f=bone['scapula'];v=trans(v,rg['scapula'])*S
r0=raster(v,f,(340,168,390,210),c);r1=fast(v,f,(340,168,390,210),c)
assert np.array_equal(r0[0],r1[0]);ok=np.isfinite(r0[1]);assert np.max(np.abs(r0[1][ok]-r1[1][ok]),initial=0)<1e-12 and np.max(np.abs(r0[2]-r1[2]),initial=0)<1e-12
names=list(bone)+[p['id']for p in sr['source']];ui=names.index('v59TrapUpper');P=Path('../high-payload');m2=json.load(open(P/'manifest.json'))
def payload(a,mode):
 q=next(x for x in m2['rows']if x['angle']==a and x['mode']==mode)
 vals=[]
 for k,h in [('hi','highSHA'),('lo','lowSHA'),('f','facesSHA')]:
  data=(P/q[k]).read_bytes();assert H(data)==q[h];vals.append(np.frombuffer(data,'<u4'if k=='f'else'<f4').reshape(-1,3))
 v=vals[0].astype(float)+vals[1];assert H(v.astype('<f8').tobytes())==q['decodedSHA'];return v,vals[2]
roi=(315,130,470,280);colors=np.array([[232,204,144],[239,232,176],[211,173,114]]+[[110,55,75]]*17,'u1')
colors[3:]=[[231,103,90],[128,109,213],[125,204,190],[219,147,220],[120,156,221],[171,100,85],[224,87,149],[120,174,100],[203,110,48],[104,220,125],[124,158,84],[155,128,215],[220,180,110],[112,180,190],[170,150,110],[180,125,180],[160,160,160]]
N=D/'neighbor-raw1430';Nrec=json.load(open(N/'receipt.json'))
for k in ['v59TrapMiddle','v58Levator','v58RhomboidMajor','v58RhomboidMinor']:
 src[k]=(np.fromfile(N/f'{k}-rest64.bin','<f8').reshape(-1,3)/S,np.fromfile(N/f'{k}-faces.bin','<u4').reshape(-1,3))
midSpec=next(x for x in sr['source'] if x['id']=='v59TrapMiddle')
midw=rd(R/'reference',midSpec['files']['rest'],'<f4') # confirmed source rest
wp=midSpec['files']['weights'];wraw=(R/'reference'/wp['name']).read_bytes();assert H(wraw)==wp['sha']
midParent=np.fromfile(N/'v59TrapMiddle-parent.bin','<u4');midOwner=np.frombuffer(wraw,'<f4')[midParent]==1
assert midOwner.sum()==276
locators={k:locator(*q) for k,q in src.items()}
def ray(k,pt,d,lim=60):
 _,l=locators[k];t=vtk.reference(0.);sub=vtk.reference(0);cell=vtk.reference(0);q=[0.,0.,0.];uv=[0.,0.,0.]
 ok=l.IntersectWithLine((pt+d*1e-5).tolist(),(pt+d*lim).tolist(),1e-9,t,q,uv,sub,cell)
 return (float(np.dot(np.asarray(q)-pt,d)),int(cell),list(q))if ok else None
rows=[];witness=[];M=Image.new('RGB',(4*310,2*320),'white');dr=ImageDraw.Draw(M)
for ri,a in enumerate([135,171]):
 ix=6+3*ri;frame=rr['frames'][ix+2];c=frame['camera'];rg=frame['bones'];pose=next(x for x in sr['poses']if x['angle']==a);assert pose['meta']['bones']==rg
 A,B=[np.array(Image.open(OUT/f'trap-compare-{j}.png').convert('RGBA')) for j in [ix,ix+2]]
 for im,j in [(A,ix),(B,ix+2)]:assert H(im[::-1].tobytes())==rr['frames'][j]['capture']['sha']
 x0,y0,x1,y1=roi;A=A[y0:y1,x0:x1];B=B[y0:y1,x0:x1];mask=beige(B);old=beige(A)
 geom={k:(trans(v,rg[k])*S,f) for k,(v,f) in bone.items()}
 for x in sr['source']: geom[x['id']]=(rd(R,pose['files'][x['id']],'<f4'),rd(R/'reference',x['files']['faces'],'<u4'))
 rasterStock=[fast(*geom[k],roi,c) for k in names];Z=np.stack([x[1]for x in rasterStock]);candidate=rasterStock.copy();candidate[ui]=fast(*payload(a,'local'),roi,c);Q=np.stack([x[1]for x in candidate])
 ia,ib=Z.argmax(0),Q.argmax(0);va=np.isfinite(Z.max(0));vb=np.isfinite(Q.max(0));bs=(ia<3)&va;bc=(ib<3)&vb
 match=bc&mask;new=match&~(bs&old);stable=match&bs&old
 def counts(idx,s):return dict(collections.Counter(names[v]for v in idx[s]))
 row=dict(angle=a,roi=roi,actualBeigeStock=int(old.sum()),actualBeigeCandidate=int(mask.sum()),cpuBoneStock=int(bs.sum()),cpuBoneCandidate=int(bc.sum()),cpuBoneAndActual=int(match.sum()),persistentMatched=int(stable.sum()),newMatched=int(new.sum()),cpuCandidateBoneById=counts(ib,bc),persistentByBone=counts(ib,stable),newByBone=counts(ib,new),newPriorLayer=counts(ia,new),cpuCandidatePrecision=float(match.sum()/max(1,bc.sum())),cpuCandidateRecall=float(match.sum()/max(1,mask.sum())))
 # Native bone-local rays: sample every pixel with matching real image and CPU bone.
 # Candidate ray coverage at neutral is evidence only; hidden muscles need not cover bone.
 d=basis(c)[2];near=[];covered=[];overlay=B[:,:,:3].copy()
 for iy,ix0 in np.argwhere(match):
  k=names[ib[iy,ix0]];j=names.index(k);tri=int(candidate[j][0][iy,ix0]);bb=candidate[j][2][iy,ix0];V,F0=geom[k];p0=inv(np.sum(V[F0[tri]]*bb[:,None],axis=0)/S,rg[k]);direction=Rotation.from_quat(rg[k]['q']).inv().apply(d)
  hits=[]
  for name in src:
   z=ray(name,p0,direction)
   if z and z[0]>0:hits.append((name,*z))
  hits.sort(key=lambda z:z[1]);hit=hits[0]if hits else None
  q=dict(angle=a,pixel=[int(iy+y0),int(ix0+x0)],bone=k,persistent=bool(stable[iy,ix0]),boneTriangle=tri,sourceBonePointMm=p0.tolist(),sourceDirection=direction.tolist(),nearest=hit,sourceCoverCount=len(hits))
  if hit and hit[1]<=20:
   near.append(hit[0]);overlay[iy,ix0]=(overlay[iy,ix0]*.25+colors[names.index(hit[0])]*.75).astype('u1')
   if hit[0]=='v59TrapUpper':q['upperOwners']=C[F[hit[2]]].tolist()
   if hit[0]=='v59TrapMiddle':q['middleOwners']=midOwner[src['v59TrapMiddle'][1][hit[2]]].tolist()
  else:overlay[iy,ix0]=(overlay[iy,ix0]*.45+np.array([27,150,205])*.55).astype('u1')
  if hit:covered.append(hit[0])
  witness.append(q)
 row['neutralClosestSource60mm']=dict(collections.Counter(covered));row['neutralClosestSource20mm']=dict(collections.Counter(near));row['neutralNoSourceWithin60mm']=int(match.sum())-len(covered)
 row['persistentNeutralClosest20mm']=dict(collections.Counter(x['nearest'][0]for x in witness if x['angle']==a and x['persistent']and x['nearest']and x['nearest'][1]<=20))
 row['newNeutralClosest20mm']=dict(collections.Counter(x['nearest'][0]for x in witness if x['angle']==a and not x['persistent']and x['nearest']and x['nearest'][1]<=20))
 rows.append(row);print(row,flush=True)
 labels=np.full(ib.shape+(3,),[17,25,38],'u1');labels[vb]=colors[ib[vb]]
 for j,(im,lab) in enumerate([(A[:,:,:3],'stock actual'),(B[:,:,:3],'local actual'),(labels,'CPU front ID'),(overlay,'neutral ray nearest')]):
  M.paste(Image.fromarray(im).resize((310,300)),(j*310,ri*320+20));dr.text((j*310+4,ri*320+3),f'{a} {lab}',fill='black')
M.save(OUT/'high-gap-rawlayer1830.jpg',quality=94)
(OUT/'high-gap-rawlayer1830.json').write_text(json.dumps(dict(scope=__doc__,roi=roi,rows=rows,sourceRayWitnesses=witness,palette={n:colors[i].tolist() for i,n in enumerate(names)},cpuRasterAgreement=True,releaseReady=False),separators=(',',':')))
