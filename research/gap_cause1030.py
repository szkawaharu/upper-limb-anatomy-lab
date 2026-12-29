"""Classify exact rendered-source projection vs pose and depth occlusion; not clinical anatomy."""
from pathlib import Path as P
import numpy as np,json,hashlib
from PIL import Image,ImageDraw
from scipy.ndimage import binary_fill_holes,binary_erosion,binary_closing,label
D=P('test-results/v077-gap-cause-1030');r=json.load(open(D/'receipt.json'));assert r['complete']
def read(tag,mode):
 f=D/(tag+'-'+mode+'.png');return np.asarray(Image.open(f).convert('RGB'),dtype=np.int16)
def mask(img,g):
 x=img[:,:,{'pec':0,'bone':1,'lat':2}[g]];others=np.delete(img,{'pec':0,'bone':1,'lat':2}[g],axis=2)
 return (x>=50)&((x-others.max(2))>=40)
def pixels(m):return int(m.sum())
def comps(m):
 l,n=label(m);counts=np.bincount(l.ravel())[1:];out=[]
 for i,size in enumerate(counts,1):
  if size<8:continue
  yy,xx=np.nonzero(l==i);out.append({'n':int(size),'bounds':[int(xx.min()),int(yy.min()),int(xx.max()),int(yy.max())]})
 return sorted(out,key=lambda x:-x['n'])[:12]
source={}
for group in ('pec','lat'):
 raw=mask(read('neutral','raw-'+group),group);common=mask(read('neutral','common-'+group),group)
 source[group]={'raw':raw,'common':common,'rawInterior':binary_erosion(raw,iterations=3),'rawClosed':binary_fill_holes(binary_closing(raw,iterations=2))}
 print('SOURCE_SCREEN',group,json.dumps({'rawPixels':pixels(raw),'commonPixels':pixels(common),'rawOnly':pixels(raw&~common),'commonOnly':pixels(common&~raw),'rawInteriorMissingCommon':pixels(source[group]['rawInterior']&~common)}))
rows=[];tiles=[]
for fr in r['frames']:
 tag=fr['pose']['tag'];normal=read(tag,'normal');restore=read(tag,'restore');assert np.array_equal(normal,restore)
 full=read(tag,'full');bone=mask(full,'bone')
 for group in ('pec','lat'):
  vis=mask(full,group);solo=mask(read(tag,'solo-'+group),group);s=source[group]
  closed=binary_fill_holes(binary_closing(solo,iterations=2));holes=closed&~solo
  # Against exact source-projection interior (same fixed camera, not a material correspondence).
  b=bone&s['rawInterior'];occluded=b&solo;missing=b&~solo
  soloHoleBone=holes&bone
  # A separately rendered target can show bone-occluded geometry, but must
  # not be interpreted as an active deformation or gap fix.
  rec={'tag':tag,'group':group,'visible':pixels(vis),'isolated':pixels(solo),'visibleOutsideSolo':pixels(vis&~solo),'sourceInteriorBone':pixels(b),'boneBehindIsolated':pixels(occluded),'boneOutsideIsolated':pixels(missing),'isolatedClosedHole':pixels(holes),'isolatedHoleBone':pixels(soloHoleBone),'boneBehindIsolatedComponents':comps(occluded),'boneOutsideIsolatedComponents':comps(missing),'boneInHoleComponents':comps(soloHoleBone),'sourceInteriorLostPoseSilhouette':pixels(s['rawInterior']&~solo)}
  rows.append(rec);print('GAP_CLASS',json.dumps(rec))
  # Export separate, plainly labelled diagnostic overlays (not application candidates).
  im=normal.astype(np.uint8).copy(); im[occluded]=[0,220,255];im[missing]=[255,180,0];im[soloHoleBone]=[255,0,255]
  tiles.append((tag+' '+group,Image.fromarray(im)))
out=Image.new('RGB',(5*390,2*700),'white');d=ImageDraw.Draw(out)
for j,(tag,image) in enumerate(tiles):
 i=j//2;g=j%2;x=i*390;y=g*700;image.thumbnail((385,660));out.paste(image,(x+(390-image.width)//2,y+28));d.text((x+5,y+5),tag,fill='black')
out.save(D/'visibility-diagnosis.jpg',quality=91)
result={'scope':__doc__,'legend':{'cyan':'visible bone inside source footprint and target-only projected mask (occlusion)','orange':'visible bone inside source footprint but no target-only sample (source-projection loss)','magenta':'visible bone in morphological isolated silhouette hole; 2-px closure diagnostic only'},'rows':rows,'releaseReady':False}
(D/'diagnosis.json').write_text(json.dumps(result,indent=2))
