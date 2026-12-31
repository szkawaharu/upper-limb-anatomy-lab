"""Independent eight-view CPU shoulder-layer screen BEFORE actual rendering.
Compare immutable current adaptive middle vs candidate with identical stock
and upper geometry, cameras and bones; do not confuse CPU masks with actual
WebKit, physical device operation or anatomical tissue coverage."""
from pathlib import Path
s=Path('research/20261231-1730/yaw-layer-attribution1730.py').read_text().split("mg='major-rigid")[0];exec(compile(s,'layer-source','exec'))
import sys
candidate=sys.argv[1];new=part(candidate,'middle');mid=names.index('v59TrapMiddle')
report=[];M=Image.new('RGB',(3*298,8*200),'white');dr=ImageDraw.Draw(M)
for ix,yaw in enumerate([315,270,225,180,135,90,45,0]):
 a,b=rr['frames'][2*ix:2*ix+2];c=a['camera'];assert c==b['camera'] and a['bones']==b['bones']==rg
 AA,BB=[np.array(Image.open(out/f'trap-compare-{j}.png').convert('RGBA')) for j in (2*ix,2*ix+1)]
 diff=np.any(AA!=BB,axis=2);yy,xx=np.where(diff);roi=(max(0,int(xx.min())-24),max(0,int(yy.min())-24),min(AA.shape[1],int(xx.max())+25),min(AA.shape[0],int(yy.max())+25));x0,y0,x1,y1=roi
 V=np.stack([fast(*(P[k]if k in P else base[k]),roi,c)[1] for k in names]);W=V.copy();W[mid]=fast(*new,roi,c)[1]
 a0=V.argmax(0);a1=W.argmax(0);v0=np.isfinite(V.max(0));v1=np.isfinite(W.max(0));b0=(a0<3)&v0;b1=(a1<3)&v1;oldNewBeige=beige(BB[y0:y1,x0:x1])&~beige(AA[y0:y1,x0:x1])
 n=b1&~b0;r=b0&~b1
 row=dict(yaw=yaw,roi=roi,currentThreeBonePixels=int(b0.sum()),candidateThreeBonePixels=int(b1.sum()),newBone=int(n.sum()),removedBone=int(r.sum()),oldActualNewBeigeRemoved=int((r&oldNewBeige).sum()),byBoneNew={k:int((n&(a1==i)).sum())for i,k in enumerate(names[:3])},byBoneRemoved={k:int((r&(a0==i)).sum())for i,k in enumerate(names[:3])},currentMiddlePixels=int(((a0==mid)&v0).sum()),candidateMiddlePixels=int(((a1==mid)&v1).sum()),changedLayerPixels=int(((a0!=a1)|(v0!=v1)).sum()))
 report.append(row);print(row,flush=True)
 pal=np.array([[220,206,169],[231,194,130],[239,227,140]]+[[126,53,69]]*17,np.uint8);pal[mid]=[210,70,170]
 for j,img in enumerate([BB[y0:y1,x0:x1,:3],None,None]):
  if img is None:
   idx,ok=(a0,v0)if j==1 else(a1,v1);img=np.full(idx.shape+(3,),[14,23,37],np.uint8);img[ok]=pal[idx[ok]]
   if j==2:img[n]=[255,80,80];img[r]=[80,230,180]
  I=Image.fromarray(img);I.thumbnail((296,176));M.paste(I,(j*298,ix*200+20));dr.text((j*298+4,ix*200+4),f'{yaw} '+['actual current','CPU current','CPU candidate'][j],fill='black')
M.save(out/'middle-multiviewlateral-cpu1730.jpg',quality=92)
(out/'middle-multiviewlateral-cpu1730.json').write_text(json.dumps(dict(scope=__doc__,candidate=candidate,rows=report,releaseReady=False),indent=2))
