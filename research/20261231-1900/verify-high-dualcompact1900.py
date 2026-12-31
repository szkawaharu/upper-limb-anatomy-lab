"""Independent actual full/compact matched same-body raw/integer upload
comparison. One-shot WebKit render-to-finish, not physical device FPS."""
from pathlib import Path
import hashlib,json,sys,numpy as np
from PIL import Image,ImageDraw
D=Path(sys.argv[1]);P=Path(sys.argv[2]);r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));n=json.load(open(D/'normal-proof-high-dualcompact1900.json'));assert r['complete']and len(r['frames'])==16 and len(n['rows'])==4 and not r['errors']
H=lambda b:hashlib.sha256(b).hexdigest();frames=[]
for i,x in enumerate(r['frames']):
 c=x['capture'];A=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert H(A[::-1].tobytes())==c['sha']and A.shape==(c['h'],c['w'],4)and c['err']==0 and not c['software']and not c['webgl2']and len(x['visible'])==17
 if x['angle'] in [135,171]:assert x['guard'] and all(np.max(np.abs(np.array(x['bones'][b][k])-np.array(v)))<=1e-12 for b,o in m['rig'][str(x['angle'])].items() for k,v in o.items())
 else:assert not x['guard']and not x['draws']
 frames.append(A)
assert np.array_equal(frames[0],frames[12])and np.array_equal(frames[1],frames[13])and np.array_equal(frames[14],frames[15])
def beige(im):
 R,G,B=np.moveaxis(im[:,:,:3].astype(float),-1,0);return(R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
rows=[];M=Image.new('RGB',(2*350,5*312),'white');dr=ImageDraw.Draw(M)
for j,(a,yaw)in enumerate([(135,315),(135,270),(135,45),(135,0),(171,315)]):
 i=2*j;x,y=r['frames'][i:i+2];A,B=frames[i:i+2];assert (x['angle'],x['yaw'],x['mode'])==(a,yaw,'full')and(y['angle'],y['yaw'],y['mode'])==(a,yaw,'compact')
 for k in ['camera','bones','fullPose','visible']:assert x[k]==y[k]
 assert len(x['draws'])==len(y['draws'])==2
 d=np.abs(A[:,:,:3].astype(int)-B[:,:,:3].astype(int));bg=A[0,-1,:3];aa,bb=beige(A),beige(B)
 row=dict(angle=a,yaw=yaw,fullBeige=int(aa.sum()),compactBeige=int(bb.sum()),meanAbsChannel=float(d.mean()),changedPixels=int((d.max(2)>0).sum()),maxChannel=int(d.max()),over30=int((d.max(2)>30).sum()),backgroundMaskDiff=int((((A[:,:,:3]==bg).all(2))!=((B[:,:,:3]==bg).all(2))).sum()),fullFinishMs=x['capture']['finish'],compactFinishMs=y['capture']['finish'],renderJsMsFull=x['capture']['js'],renderJsMsCompact=y['capture']['js'],fullElapsed=x['captureElapsedMs'],compactElapsed=y['captureElapsedMs'])
 if yaw==315:
  roi=(slice(130,280),slice(315,470));upper=beige(frames[10 if a==135 else 11]);row.update(upperRoi=int(upper[roi].sum()),fullRoi=int(aa[roi].sum()),compactRoi=int(bb[roi].sum()))
 rows.append(row)
 for k,(im,lab)in enumerate([(A,'full'),(B,'compact')]):
  im=Image.fromarray(im).convert('RGB');im.thumbnail((350,292));M.paste(im,(k*350,j*312+20));dr.text((k*350+3,j*312+4),f'{a}/{yaw} {lab}',fill='black')
M.save(D/'high-dualcompact-montage1900.jpg',quality=94);(D/'high-dualcompact-actual-proof1900.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,rawFramesVerified=16,normalRows=4,sameBodyRigCamera=True,exactReturnAndGuard=True,releaseReady=False),indent=2));print(rows)
