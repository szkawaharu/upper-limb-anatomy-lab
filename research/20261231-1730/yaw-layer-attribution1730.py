"""Eight matched real WebKit views, independent 3 shoulder bones / 17 muscle
front-depth attribution. CPU masks are approximate: other bones/soft parts
and exact GPU rasterization/shading are not included. No diagnostic claim.
Compare stock, adaptive upper+middle, and research major candidate only on CPU."""
from pathlib import Path
s=Path('research/20261231-1530/middle-cpu-sweep1530.py').read_text().split("roi=(315,135,495,265);a=105")[0]
exec(compile(s,'cpu-layer-source','exec'))
import ctypes as ct,subprocess,collections
G=Path('../grid1700');out=G/'yaws-actual-1700';rr=json.load(open(out/'receipt.json'));assert rr['complete']
so=Path('/tmp/fast-raster1730.so')
if not so.exists():subprocess.run(['g++','-std=c++17','-O3','-shared','-fPIC','-o',str(so),'research/20261231-1730/fast-raster1730.cpp'],check=True)
lib=ct.CDLL(str(so));fptr=lib.raster;p=ct.c_void_p;fptr.argtypes=[p,p,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,p,p,p];fptr.restype=None
def fast(V,F,roi,c):
 v=np.ascontiguousarray(project(V,c),dtype='<f8');f=np.ascontiguousarray(F,dtype='<u4');x0,y0,x1,y1=roi;w=x1-x0;h=y1-y0;d=np.empty((h,w),'<f8');i=np.empty((h,w),'<i4');b=np.empty((h,w,3),'<f8')
 fptr(v.ctypes.data,f.ctypes.data,len(f),x0,y0,w,h,d.ctypes.data,i.ctypes.data,b.ctypes.data)
 return i,d,b
# Compare original independent Python implementation on same source view.
r0=rr['frames'][0];c=r0['camera'];rg=r0['bones'];vx,ff=bone['clavicle'];v=trans(vx,rg['clavicle'])*S;roi=(345,160,420,230);a=raster(v,ff,roi,c);b=fast(v,ff,roi,c);assert np.array_equal(a[0],b[0]);valid=np.isfinite(a[1]);assert np.max(np.abs(a[1][valid]-b[1][valid]),initial=0)<1e-12 and np.max(np.abs(a[2]-b[2]),initial=0)<1e-12
rows=[];poses=[105];pose=next(x for x in sr['poses']if x['angle']==105);assert rg==pose['meta']['bones'];names=list(bone)+[r['id']for r in sr['source']]
base={k:(trans(v,rg[k])*S,f) for k,(v,f) in bone.items()}
for rec in sr['source']:base[rec['id']]=(rd(R,pose['files'][rec['id']],'<f4'),rd(R/'reference',rec['files']['faces'],'<u4'))
def part(t,k):
 q=D/(t+'-part');r=json.load(open(q/'receipt.json'));assert r['ownerFloat32Exact']and r['areaViolations']==r['edgeViolations']==0
 v=np.fromfile(q/(k+'-decoded.bin'),'<f8').reshape(-1,3);f=np.fromfile(q/(k+'-faces.bin'),'<u4').reshape(-1,3);assert H(v.tobytes())==r['decodedSHA']and H(f.tobytes())==r['facesSHA']
 return v,f
P={'v59TrapUpper':part('trap-intermediate-105-1500-rayfit1530','trap'),'v59TrapMiddle':part('middle-last-local-h2-1600-combined-adaptive1630','middle')}
mg='major-rigid0.1-a105-h4-1700-contactguard1700';import sys
if len(sys.argv)>1:mg=sys.argv[1]
major=part(mg,'major');mi=names.index('v58RhomboidMajor')
colors=np.array([[200,196,164],[230,198,140],[239,212,133]]+[[110,55,75]]*17,np.uint8)
pal=[[231,103,90],[128,109,213],[125,204,190],[219,147,220],[120,156,221],[171,100,85],[224,87,149],[120,174,100],[203,110,48],[104,220,125],[124,158,84],[155,128,215],[220,180,110],[112,180,190],[170,150,110],[180,125,180],[160,160,160]]
colors[3:]=pal
M=Image.new('RGB',(4*330,8*205),'white');draw=ImageDraw.Draw(M)
for ix,yaw in enumerate([315,270,225,180,135,90,45,0]):
 ra,rb=rr['frames'][2*ix:2*ix+2];c=ra['camera'];assert c==rb['camera']and ra['bones']==rb['bones']==rg
 A,B=[np.array(Image.open(out/f'trap-compare-{j}.png').convert('RGBA')) for j in (2*ix,2*ix+1)]
 for q,r in [(A,ra),(B,rb)]:assert H(q[::-1].tobytes())==r['capture']['sha']
 diff=np.any(A!=B,axis=2);yy,xx=np.where(diff)
 # Compare same visible changed-region + fixed margin; not entire anatomy.
 x0,y0=max(0,int(xx.min())-24),max(0,int(yy.min())-24);x1,y1=min(A.shape[1],int(xx.max())+25),min(A.shape[0],int(yy.max())+25);roi=(x0,y0,x1,y1)
 Z=np.stack([fast(*base[k],roi,c)[1]for k in names]);V=Z.copy()
 for n,v in P.items():V[names.index(n)]=fast(*v,roi,c)[1]
 W=V.copy();W[mi]=fast(*major,roi,c)[1]
 ident=lambda d:(d.argmax(0),np.isfinite(d.max(0)))
 ia,va=ident(Z);ib,vb=ident(V);ic,vc=ident(W)
 ba=(ia<3)&va;bb=(ib<3)&vb;bc=(ic<3)&vc
 ab=beige(A[y0:y1,x0:x1]);ac=beige(B[y0:y1,x0:x1])
 def by(a,mask):return {names[i]:int((a[mask]==i).sum()) for i in np.unique(a[mask])}
 new=bb&~ba;removed=ba&~bb
 row=dict(yaw=yaw,roi=roi,actualBeigeStock=int(ab.sum()),actualBeigeAdaptive=int(ac.sum()),actualNew=int((ac&~ab).sum()),actualRemoved=int((ab&~ac).sum()),cpuBoneStock=int(ba.sum()),cpuBoneAdaptive=int(bb.sum()),cpuBoneMajor=int(bc.sum()),cpuNewByBone=by(ib,new),cpuPriorLayerNew=by(ia,new),cpuRemovedByBone=by(ia,removed),cpuNewAndActualBeige=int((new&ac&~ab).sum()),majorNewBone=int((bc&~bb).sum()),majorRemovedBone=int((bb&~bc).sum()),majorNewByBone=by(ic,bc&~bb),majorRemovedByBone=by(ib,bb&~bc),majorLayerPixels=int(((ic==mi)&vc).sum()),majorReplacedLayers=by(ib,(ic==mi)&vc&(ib!=mi)),majorLostToLayers=by(ic,(ib==mi)&vb&(ic!=mi)))
 rows.append(row);print(row,flush=True)
 for j,(im,lab) in enumerate([(A[y0:y1,x0:x1,:3],'stock WebKit'),(B[y0:y1,x0:x1,:3],'adaptive WebKit'),(None,'adaptive CPU'),(None,'major CPU')]):
  if im is None:
   idx,v=(ib,vb)if j==2 else(ic,vc);im=np.full(idx.shape+(3,),[17,25,38],np.uint8);im[v]=colors[idx[v]]
  ii=Image.fromarray(im);ii.thumbnail((328,182));M.paste(ii,(330*j,205*ix+20));draw.text((330*j+4,205*ix+4),f'{yaw} {lab}',fill='black')
M.save(out/'yaw-layer-major1730.jpg',quality=92)
(out/'yaw-layer-attribution1730.json').write_text(json.dumps(dict(scope=__doc__,majorMode=mg,pythonRasterAgreement=True,rows=rows,releaseReady=False),indent=2))
