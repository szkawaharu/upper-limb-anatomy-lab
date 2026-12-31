"""Same-camera CPU projection of three shoulder bones and 17 muscles.
Only compare front-layer proxy against exact known ordinary WebKit
beige pixels; missing torso/head occlusion means this is not full renderer.
Map visible gap components to bone/source coordinates and adjacent muscles."""
from pathlib import Path
from scipy.ndimage import label,binary_dilation,distance_transform_edt
import numpy as np,json,hashlib
from PIL import Image,ImageDraw
D=Path('../grid1400');G=Path('../grid0130');O=Path('../grid0100/C-actual');P=Path('../grid0100/C-payload')
src=Path('research/20261231-2130/alpha5-projection2130.py').read_text().split("tag0=")[0]
src=src.replace("O=Path('../actual-shared-h6-webkit2130')","O=Path('../grid0100/C-actual')").replace("P=Path('../grid1400/actual-shared-h6-2100')","P=Path('../grid0100/C-payload')").replace("G=Path('../grid2130')","G=Path('../grid0130')")
exec(compile(src,'projection-setup','exec'))
def exactPart(tag,prefix):
 p=D/(tag+'-part');q=json.load(open(p/'receipt.json'))
 def read(key,t,h):b=(p/(prefix+'-'+key+'.bin')).read_bytes();assert H(b)==q[h];return np.frombuffer(b,t).reshape(-1,3)
 return read('decoded','<f8','decodedSHA'),read('faces','<u4','facesSHA')
def beige(a):
 R,G,B=np.moveaxis(a[:,:,:3].astype(float),-1,0);return(R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
rows=[];M=Image.new('RGB',(365*3,340*2),'white');dr=ImageDraw.Draw(M);palette=np.array([[232,194,143],[238,237,181],[211,173,114]]+[[70+(i*37)%160,50+(i*71)%150,50+(i*97)%160]for i in range(17)],'u1')
A=exactPart('upper-contact-h3-bidirectional-b0130','trap');B=exactPart('middle-shoulder-gap-a0130-hybrid','middle')
for vi,(yaw,ix)in enumerate([(45,8),(0,11)]):
 fr=rr['frames'][ix];assert fr['angle']==135 and fr['yaw']==yaw and fr['close'];c=fr['camera'];rg=fr['bones'];pose=next(x for x in sr['poses']if x['angle']==135);assert pose['meta']['bones']==rg
 stock={k:(trans(v,rg[k])*S,F)for k,(v,F)in bone.items()}
 for x in sr['source']:stock[x['id']]=(rd(R,pose['files'][x['id']],'<f4'),rd(R/'reference',x['files']['faces'],'<u4'))
 g=dict(stock);g.update(geom2);g[mid]=payload(mid,'pose-135');g[post]=payload(post,'pose-135')
 roi=(0,0,c['w'],c['h']);rast=[fast(*g[k],roi,c)for k in names];Z=np.stack([v[1]for v in rast]);ind=Z.argmax(0);valid=np.isfinite(Z.max(0));mask=valid&(ind<3)
 im=np.array(Image.open(O/f'trap-compare-{ix}.png').convert('RGBA'));assert H(im[::-1].tobytes())==fr['capture']['sha'];actual=beige(im)
 match=mask&actual;pred=Z.copy();pred[names.index('v59TrapUpper')]=fast(*A,roi,c)[1];pred[names.index('v59TrapMiddle')]=fast(*B,roi,c)[1];newInd=pred.argmax(0);newValid=np.isfinite(pred.max(0));newMask=newValid&(newInd<3)
 rec=dict(yaw=yaw,actualBeige=int(actual.sum()),proxyShoulderBonePixels=int(mask.sum()),matchedActualBeige=int(match.sum()),matchedFractionActual=float(match.sum()/max(actual.sum(),1)),matchedFractionProxy=float(match.sum()/max(mask.sum(),1)),candidateProxyPixels=int(newMask.sum()),newProxyBone=int((newMask&~mask).sum()),removedProxyBone=int((mask&~newMask).sum()),components=[])
 pic=Image.fromarray(im[:,:,:3]);lab=np.full(ind.shape+(3,),[17,25,38],'u1');lab[valid]=palette[ind[valid]];draw=ImageDraw.Draw(pic)
 for k,bname in enumerate(names[:3]):
  # Select solid proxy bone components supported by actual beige pixels.
  lm,n=label(match&(ind==k))
  for j0 in range(1,n+1):
   ma=lm==j0;cnt=int(ma.sum())
   if cnt<100:continue
   ys,xs=np.where(ma);raster=rast[k];fi=raster[0][ma];bc=raster[2][ma];assert (fi>=0).all()
   src=np.einsum('ij,ijk->ik',bc,bone[bname][0][bone[bname][1][fi]])
   posed=np.einsum('ij,ijk->ik',bc,g[bname][0][g[bname][1][fi]])/S
   ring=binary_dilation(ma,iterations=4)&~ma&valid&(ind>=3)
   nb={names[i]:int((ring&(ind==i)).sum())for i in np.unique(ind[ring])}
   nb=dict(sorted(nb.items(),key=lambda x:-x[1]));box=[int(xs.min()),int(ys.min()),int(xs.max()),int(ys.max())]
   rec['components'].append(dict(bone=bname,visiblePixels=cnt,bbox=box,boneSourceBoundsMm=[src.min(0).tolist(),src.max(0).tolist()],bonePoseBoundsMm=[posed.min(0).tolist(),posed.max(0).tolist()],adjacentMuscleProxyPixels=nb,medianMaskDistancePx=float(np.median(distance_transform_edt(ma)[ma])),maxMaskDistancePx=float(distance_transform_edt(ma).max())))
   draw.rectangle(box,outline=(255,215,0),width=2);draw.text((box[0],box[1]),bname,fill=(255,255,0))
 rows.append(rec);print({k:v for k,v in rec.items()if k!='components'},'components',[(x['bone'],x['visiblePixels'],x['adjacentMuscleProxyPixels'])for x in rec['components']],flush=True)
 delta=im[:,:,:3].copy();delta[newMask&~mask]=[255,60,60];delta[mask&~newMask]=[60,255,100]
 for j,img in enumerate([pic,Image.fromarray(lab),Image.fromarray(delta)]):
  img.thumbnail((360,315));M.paste(img,(j*365,vi*340+20));dr.text((j*365+4,vi*340+4),f'{yaw} '+['actual + matched bone box','CPU front IDs','bidirectional proxy delta'][j],fill='black')
M.save(G/'visible-shoulder-a-proxy0130.jpg',quality=94);(G/'visible-shoulder-a-proxy0130.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
