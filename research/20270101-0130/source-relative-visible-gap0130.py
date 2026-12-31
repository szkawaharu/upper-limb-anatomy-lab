"""Source-bound diagnostic of visible scapula/humerus/clavicle patches.
Map matched beige pixels to the exact original rigid bone surface. Query
distance to each original and actual displayed muscle (same atlas IDs).
This distinguishes source-existing exposure from increased separation,
not medical proof, not permission to erase visible bone or move pins."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,sys,gzip
from scipy.ndimage import label,binary_dilation
from PIL import Image,ImageDraw
D=Path('../grid1400');G=Path('../grid0130');O=Path('../grid0100/C-actual');P=Path('../grid0100/C-payload')
src=Path('research/20261231-2130/alpha5-projection2130.py').read_text().split("tag0=")[0]
src=src.replace("O=Path('../actual-shared-h6-webkit2130')","O=Path('../grid0100/C-actual')").replace("P=Path('../grid1400/actual-shared-h6-2100')","P=Path('../grid0100/C-payload')").replace("G=Path('../grid2130')","G=Path('../grid0130')")
exec(compile(src,'projection-setup','exec'))
def read(p,t,h):b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
def beige(a):
 R,G,B=np.moveaxis(a[:,:,:3].astype(float),-1,0);return(R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
def orig(r):
 f=r['files'];v=read(f['source']['path'],f['source']['dtype'],f['source']['hash']);F=read(f['source-faces']['path'],'<u4',f['source-faces']['hash'])
 if r['sourceUnits']=='atlas':v=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S]
 elif r['sourceUnits']=='world':v=v/S
 elif r['sourceUnits']!='mm':raise ValueError(r['sourceUnits'])
 return v,F
def actual(r):
 f=r['files'];return read(f['positions']['path'],f['positions']['dtype'],f['positions']['hash']).astype(float)/S,read(f['faces']['path'],'<u4',f['faces']['hash'])
def exactPart(tag,prefix):
 p=D/(tag+'-part');q=json.load(open(p/'receipt.json'))
 return read(p/(prefix+'-decoded.bin'),'<f8',q['decodedSHA'])/S,read(p/(prefix+'-faces.bin'),'<u4',q['facesSHA'])
ns=json.load(open('../grid0100/actual-neighbors0100.json'));ns=[r for r in ns['neighbors']if 135. in r['angles']];assert len(ns)==16 # upper and other muscles except middle
# Add original middle source/actual displayed H4 to table.
md=json.load(open('../grid0100/upper-neighbors0100.json'));mrow=next(x for x in md['neighbors']if x['muscle']=='v59TrapMiddle');ns+=[mrow];assert len(ns)==17 and len({x['muscle']for x in ns})==17
muscles=[x['muscle']for x in ns];source={x['muscle']:orig(x)for x in ns};posed={x['muscle']:actual(x)for x in ns}
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
rows=[];witness=[];mont=Image.new('RGB',(365*2,340*2),'white');dr=ImageDraw.Draw(mont)
for vi,(yaw,ix)in enumerate([(45,8),(0,11)]):
 fr=rr['frames'][ix];c=fr['camera'];rg=fr['bones'];assert fr['angle']==135 and fr['yaw']==yaw and fr['close'];pose=next(x for x in sr['poses']if x['angle']==135);assert pose['meta']['bones']==rg
 geom={k:(trans(v,rg[k])*S,F)for k,(v,F)in bone.items()}
 for k,(v,F)in posed.items():geom[k]=(v*S,F)
 # Match previous verified projected colors by exact camera/rig.
 roi=(0,0,c['w'],c['h']);rast=[fast(*geom[k],roi,c)for k in names];Z=np.stack([v[1]for v in rast]);ind=Z.argmax(0);valid=np.isfinite(Z.max(0));im=np.array(Image.open(O/f'trap-compare-{ix}.png').convert('RGBA'));assert H(im[::-1].tobytes())==fr['capture']['sha'];ma=beige(im)&valid&(ind<3)
 yy,xx=np.where(ma);bidx=ind[ma];srcPts=np.empty((len(xx),3));posedPts=srcPts.copy();boneFi=np.empty(len(xx),'i8')
 for j,k in enumerate(names[:3]):
  take=bidx==j; y,x=yy[take],xx[take];r=rast[j];fi=r[0][y,x];bc=r[2][y,x];boneFi[take]=fi
  srcPts[take]=np.einsum('ij,ijk->ik',bc,bone[k][0][bone[k][1][fi]])
  posedPts[take]=np.einsum('ij,ijk->ik',bc,geom[k][0][geom[k][1][fi]])/S
 S0=[];D0=[];Fs=[];Fp=[];BCp=[];Bflags=[]
 for k in muscles:
  v,f=source[k]
  with nd.Mesh(v,f)as M:d0,fi,bc,fl,_=M.query(srcPts,threads=4)
  v,f=posed[k]
  with nd.Mesh(v,f)as M:d1,fp,bp,fl1,_=M.query(posedPts,threads=4)
  S0.append(d0);D0.append(d1);Fs.append(fl);Fp.append(fp);BCp.append(bp);Bflags.append(fl1)
 S0=np.array(S0);D0=np.array(D0);flags=(np.stack(Fs)!=0)|(np.stack(Bflags)!=0)
 a=np.argmin(S0,axis=0);b=np.argmin(D0,axis=0);cols=np.arange(len(a));smin=S0[a,cols];dmin=D0[b,cols];same=D0[a,cols];increase=dmin-smin
 # No assertion that source exposure is absence of anatomical muscle:
 # 'newly separated' only flags change relative to this atlas model.
 gap=(smin<=.5)&(dmin>1.)&(increase>.5)&~flags[a,cols]&~flags[b,cols]
 big=(smin<=.5)&(dmin>2.)&(increase>1.)&~flags[a,cols]&~flags[b,cols]
 rec=dict(yaw=yaw,matchedShoulderBonePixels=len(a),newlySeparatedProxyPixels=int(gap.sum()),largeNewSeparationProxyPixels=int(big.sum()),sourceNearOrInside=int((smin<=.5).sum()),poseFar1Mm=int((dmin>1.).sum()),uncertainAny=int(flags.any(0).sum()),components=[])
 marked=np.zeros(ma.shape,bool);marked[yy[gap],xx[gap]]=True
 heat=im[:,:,:3].copy();heat[yy[gap],xx[gap]]=[255,170,30];heat[yy[big],xx[big]]=[255,60,60]
 for j,k in enumerate(names[:3]):
  lm,n=label(ma&(ind==j))
  for ci in range(1,n+1):
   q=(lm[yy,xx]==ci);count=int(q.sum())
   if count<100:continue
   y,x=yy[q],xx[q];qi=np.flatnonzero(q);gq=q&gap
   h0={muscles[id]:int((a[q]==id).sum())for id in np.unique(a[q])}
   h1={muscles[id]:int((a[gq]==id).sum())for id in np.unique(a[gq])}
   rr0=dict(bone=k,pixels=count,newlySeparated=int(gq.sum()),largeNewSeparation=int((q&big).sum()),bbox=[int(x.min()),int(y.min()),int(x.max()),int(y.max())],sourceNearestDistanceQuantilesMm=np.quantile(smin[q],[0,.25,.5,.75,1]).tolist(),poseNearestDistanceQuantilesMm=np.quantile(dmin[q],[0,.25,.5,.75,1]).tolist(),sourceNearestMuscles=dict(sorted(h0.items(),key=lambda r:-r[1])),newGapSourceNearestMuscles=dict(sorted(h1.items(),key=lambda r:-r[1])))
   rec['components'].append(rr0)
 # Select unique approx 1mm source bone bins for targetable new source-gap witnesses, ranked by clearance loss.
 seen=set()
 for i in np.argsort(-increase):
  if not gap[i]:continue
  n0=int(a[i]);n1=int(b[i]);k=muscles[n0];v,f=posed[k];fi=int(Fp[n0][i]);bary=BCp[n0][i];C=bary@v[f[fi]]
  key=(names[bidx[i]],k,tuple(np.floor(srcPts[i]).astype(int)))
  if key in seen:continue
  seen.add(key);witness.append(dict(yaw=yaw,pixel=[int(xx[i]),int(yy[i])],bone=names[bidx[i]],boneSourceMm=srcPts[i].tolist(),bonePosedMm=posedPts[i].tolist(),sourceNearestMuscle=k,poseNearestMuscle=muscles[n1],sourceDistanceMm=float(smin[i]),poseNearestDistanceMm=float(dmin[i]),sameSourceMusclePoseDistanceMm=float(same[i]),sourceSeparationIncreaseMm=float(increase[i]),posedMuscleFace=fi,posedMuscleBary=bary.tolist(),posedMuscleClosestMm=C.tolist()))
  if len(seen)>=500:break
 rows.append(rec);print(yaw,{k:v for k,v in rec.items()if k!='components'},[(x['bone'],x['pixels'],x['newlySeparated'],x['newGapSourceNearestMuscles'])for x in rec['components']],flush=True)
 for j,z in enumerate([Image.fromarray(im[:,:,:3]),Image.fromarray(heat)]):
  z.thumbnail((360,315));mont.paste(z,(365*j,340*vi+20));dr.text((365*j+4,340*vi+4),f'{yaw} '+['actual','atlas separation proxy orange/red'][j],fill='black')
mont.save(G/'source-relative-gap0130.jpg',quality=94);(G/'source-relative-gap0130.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,witnessCount=len(witness),releaseReady=False),indent=2));(G/'source-relative-gap-witnesses0130.json.gz').write_bytes(gzip.compress(json.dumps(witness,separators=(',',':')).encode(),mtime=0))
