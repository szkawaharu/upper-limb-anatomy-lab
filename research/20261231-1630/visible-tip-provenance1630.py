"""Read-only provenance of the two visible pointed contours in the
105° rear actual frame. Target ROIs from inspected matched screenshot.
CPU labels are approximate and not clinical segmentation."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path('../grid1400');G=Path('../grid1600');R=Path('/tmp/stock-component1000');S=.00555;z=np.load(G/'visible-contour1630.npz');names=z['names'].tolist();dep=np.stack([z[f'depth_{i}'] for i in range(len(names))]);k=dep.argmax(0);valid=np.isfinite(dep.max(0));roi=(315,135,495,265);out=[]
for label,mid,rect,tag,stem in [('upper pointed border','v59TrapUpper',(365,185,382,204),'trap-intermediate-105-1500-rayfit1530','trap'),('middle pointed border','v59TrapMiddle',(392,169,412,188),'middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600','middle')]:
 i=names.index(mid);x0,y0,x1,y1=rect;sl=(slice(y0-roi[1],y1-roi[1]),slice(x0-roi[0],x1-roi[0]));mask=(k==i)&valid;edge=mask&np.logical_or.reduce([np.roll(~mask,1,0),np.roll(~mask,-1,0),np.roll(~mask,1,1),np.roll(~mask,-1,1)]);boneNear=np.zeros_like(mask)
 for ax,dir in [(0,1),(0,-1),(1,1),(1,-1)]:boneNear|=np.roll((k<3)&valid,dir,ax)
 take=np.zeros_like(mask);take[sl]=True;pix=np.argwhere(edge&boneNear&take);P=D/(tag+'-part');pa=np.fromfile(P/(stem+'-parents.bin'),'<u4');F=np.fromfile(P/(stem+'-faces.bin'),'<u4').reshape(-1,3);V=np.fromfile(P/(stem+'-decoded.bin'),'<f8').reshape(-1,3)/S;X=np.fromfile(P/(stem+'-source-mm.bin'),'<f8').reshape(-1,3);faces=z[f'face_{i}'];bary=z[f'bary_{i}']
 if stem=='trap':
  OO=np.fromfile(D/'trap/trap-owner.u8','u1');Fo=np.fromfile(D/'trap/trap-faces.u32','<u4').reshape(-1,3)
 else:
  raw=np.fromfile(D/'neighbor-raw1430/v59TrapMiddle-parent.bin','<u4');sr=json.load(open(R/'receipt.json'));r=next(x for x in sr['source']if x['id']==mid);w=np.fromfile(R/'reference'/r['files']['weights']['name'],'<f4');OO=(w[raw]==1).astype('u1');Fo=np.fromfile(D/'middle-canonical1430/faces.u32','<u4').reshape(-1,3)
 rows=[]
 for y,x in pix:
  f=int(faces[y,x]);b=bary[y,x];p=int(pa[f]);vs=V[F[f]];xs=X[F[f]];v=b@vs;xx=b@xs;srcn=np.cross(xs[1]-xs[0],xs[2]-xs[0]);dstn=np.cross(vs[1]-vs[0],vs[2]-vs[0]);ratio=np.linalg.norm(dstn)/np.linalg.norm(srcn);rows.append(dict(pixel=[int(x+roi[0]),int(y+roi[1])],child=f,parent=p,sourceOwners=OO[Fo[p]].tolist(),areaRatio=float(ratio),sourceMm=xx.tolist(),actualMm=v.tolist()))
 out.append(dict(label=label,muscle=mid,rect=rect,borderPixels=len(rows),uniqueParents=len(set(r['parent']for r in rows)),fullyFree=sum(not any(r['sourceOwners'])for r in rows),allOwners=sum(all(r['sourceOwners'])for r in rows),ownerMixed=sum(any(r['sourceOwners'])and not all(r['sourceOwners'])for r in rows),rows=rows))
 print(label,'pixels',len(rows),'free',out[-1]['fullyFree'],'all owner',out[-1]['allOwners'],'mixed',out[-1]['ownerMixed'])
Path(G/'visible-tip-provenance1630.json').write_text(json.dumps(dict(scope=__doc__,rows=out,releaseReady=False),indent=2))
