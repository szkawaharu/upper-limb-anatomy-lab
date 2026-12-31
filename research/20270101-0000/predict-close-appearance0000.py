"""Ideal CPU shader prediction in the shared visible deltoid interior,
validated against exact known ordinary WebKit dual image. Other pixels
are unchanged backdrop or marked as not predictive. Not actual render."""
from pathlib import Path
import json,numpy as np,sys,hashlib
from scipy.ndimage import distance_transform_edt
from PIL import Image,ImageDraw
tag=sys.argv[1];base='direct-close-dual2330';root=Path('../grid2330/dual-actual');pl=Path('../grid2330/dual-payload');out=Path('../grid0000')
src=Path('research/20261231-2130/alpha5-projection2130.py').read_text().split("tag0=")[0]
src=src.replace("O=Path('../actual-shared-h6-webkit2130')",f"O=Path({str(root)!r})").replace("P=Path('../grid1400/actual-shared-h6-2100')",f"P=Path({str(pl)!r})").replace("G=Path('../grid2130')",f"G=Path({str(out)!r})");exec(compile(src,'projection-setup','exec'))
src=Path('research/20270101-0000/classify-close-band0000.py').read_text();exec(src[src.index('def vn('):src.index('geomData=')])
def mesh(t,k):
 p=D/(t+'-parts');a=next(x for x in json.load(open(p/'receipt.json'))['rows']if x['id']==k);V=np.fromfile(p/f'{k}-decoded.bin','<f8').reshape(-1,3);F=np.fromfile(p/f'{k}-faces.bin','<u4').reshape(-1,3);assert H(V.tobytes())==a['decodedSHA']and H(F.tobytes())==a['facesSHA'];return V,F
ks=[mid,post];M={t:{k:mesh(t,k)for k in ks}for t in [base,tag]};N={t:{k:vn(*M[t][k])for k in ks}for t in M};rows=[];mont=Image.new('RGB',(3*370,2*340),'white');dr=ImageDraw.Draw(mont);co=np.array([.2126,.7152,.0722])
for vi,(yaw,ix) in enumerate([(45,12),(0,14)]):
 fr=rr['frames'][ix];c=fr['camera'];rg=fr['bones'];pose=next(x for x in sr['poses']if x['angle']==135);assert pose['meta']['bones']==rg
 geom={k:(trans(v,rg[k])*S,ff)for k,(v,ff)in bone.items()}
 for a in sr['source']:geom[a['id']]=(rd(R,pose['files'][a['id']],'<f4'),rd(R/'reference',a['files']['faces'],'<u4'))
 geom.update(geom2);roi=(0,0,c['w'],c['h']);im=np.array(Image.open(O/f'trap-compare-{ix}.png').convert('RGBA'));assert H(im[::-1].tobytes())==fr['capture']['sha'];rgb=im[:,:,:3];shape=rgb.shape[:2];maps={};same={}
 for t in [base,tag]:
  geom.update(M[t]);rrs=[fast(*geom[k],roi,c)for k in names];Z=np.stack([q[1]for q in rrs]);ind=Z.argmax(0);valid=np.isfinite(Z.max(0));pred=np.zeros(shape+(3,))
  for k in ks:
   j=names.index(k);V,F=M[t][k];mask=valid&(ind==j);v=rrs[j][0][mask];bc=rrs[j][2][mask];nr=normalize(np.einsum('ij,ijk->ik',bc,N[t][k][F[v]]));ww=np.einsum('ij,ijk->ik',bc,V[F[v]]);p,_=shader(nr,ww);pred[mask]=p
  maps[t]=(ind,valid,pred);del rrs,Z
 A,V,P=maps[base];B,W,Q=maps[tag];common=V&W&(A==B)&np.isin(A,[mi,pi]);changed=(V&(np.isin(A,[mi,pi])))^(W&(np.isin(B,[mi,pi])));prediction=rgb.astype(float).copy();prediction[common]+=Q[common]-P[common];prediction=np.clip(prediction,0,255).astype('u1');prediction[changed]=[190,170,30]
 y,x=np.indices(shape);red=(rgb[:,:,0]>25)&(rgb[:,:,0]>rgb[:,:,1]*1.3)&(rgb[:,:,0]>rgb[:,:,2]*1.2)
 for k in ks:
  j=names.index(k);m=common&(A==j)&red&(distance_transform_edt(common&(A==j))>3);band=m&(y>=200)&(y<=485)&(x>=200);a=rgb@co;p=P@co;q=Q@co
  ri=dict(view=yaw,muscle=k,commonPixels=int(m.sum()),bandPixels=int(band.sum()),baselineCorr=float(np.corrcoef(a[m],p[m])[0,1]),baselineMAE=float(np.mean(abs(a[m]-p[m]))),scales=[])
  for step in [2,6,10]:
   for dy,dx in [(0,step),(step,0)]:
    z=band[:shape[0]-dy,:shape[1]-dx]&band[dy:,dx:]
    def diff(v):return abs(v[dy:,dx:]-v[:shape[0]-dy,:shape[1]-dx])[z]
    pa,qa=diff(p),diff(q);a0=diff(a);hi=a0>=np.quantile(a0,.9)
    ri['scales'].append(dict(step=step,axis=[dy,dx],count=int(z.sum()),meanPred=[float(pa.mean()),float(qa.mean())],p90Pred=[float(np.quantile(pa,.9)),float(np.quantile(qa,.9))],meanHighActualBaseline=[float(pa[hi].mean()),float(qa[hi].mean())]))
  rows.append(ri);print(k,yaw,ri['scales'],flush=True)
 for j,p in enumerate([Image.fromarray(rgb),Image.fromarray(prediction),Image.fromarray(np.clip(Q,0,255).astype('u1'))]):
  p.thumbnail((365,313));mont.paste(p,(j*370,vi*340+22));dr.text((j*370+3,vi*340+3),f'{yaw} {["actual dual","CPU delta proxy (gold uncertain)","CPU candidate deltoid only"][j]}',fill='black')
mont.save(out/(tag+'-predicted-appearance0000.jpg'),quality=94);(out/(tag+'-predicted-appearance0000.json')).write_text(json.dumps(dict(scope=__doc__,candidate=tag,rows=rows,releaseReady=False),indent=2))
