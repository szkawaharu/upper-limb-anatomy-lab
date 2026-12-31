"""Same-camera exact source pose-normal and shader decomposition of
visible close-up broad folds. Actual RGBA is independently hashed;
CPU front-layer, ideal shader and local source-normal comparisons are
diagnostic, not proof of clinical anatomy or a release gate."""
from pathlib import Path
import numpy as np, json, gzip, sys, os, hashlib
from scipy.ndimage import distance_transform_edt
from PIL import Image,ImageDraw
tag=sys.argv[1] if len(sys.argv)>1 else 'direct-close-dual2330';name=sys.argv[2] if len(sys.argv)>2 else 'dual'
root=Path('../grid2330')/(name+'-actual');pl=Path('../grid2330')/(name+'-payload');out=Path('../grid0000');out.mkdir(exist_ok=True)
src=Path('research/20261231-2130/alpha5-projection2130.py').read_text().split("tag0=")[0]
src=src.replace("O=Path('../actual-shared-h6-webkit2130')",f"O=Path({str(root)!r})").replace("P=Path('../grid1400/actual-shared-h6-2100')",f"P=Path({str(pl)!r})").replace("G=Path('../grid2130')",f"G=Path({str(out)!r})")
exec(compile(src,'projection-setup','exec'))
def vn(V,F):
 T=V[F];n=np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]);a=np.zeros_like(V)
 for j in range(3):np.add.at(a,F[:,j],n)
 return a/np.maximum(np.linalg.norm(a,axis=1)[:,None],1e-30)
def normalize(q):return q/np.maximum(np.linalg.norm(q,axis=-1,keepdims=True),1e-30)
def angle(a,b):return np.rad2deg(np.arccos(np.clip(np.sum(a*b,axis=-1),-1,1)))
def shader(N,W):
 n=normalize(N);a=normalize(np.array([-.42,.78,.63]));b=normalize(np.array([.77,.36,-.33]));d=.43+.40*np.maximum(n@a,0)+.20*np.maximum(n@b,0)
 grain=np.sin(W[:,0]*71+np.sin(W[:,1]*32)*1.8)*np.sin(W[:,1]*109+W[:,2]*57)
 weave=np.sin(W[:,1]*64+W[:,0]*27);micro=.94+.055*weave+.028*grain
 ref=-a+2*(n@a)[:,None]*n;spec=np.maximum(ref@normalize(np.array([.4,.5,1.])),0)**22
 color=np.array([.67,.26,.30]);rgb0=255*(d[:,None]*color+spec[:,None]*[.055,.065,.078]);rgb=255*(d[:,None]*micro[:,None]*color+spec[:,None]*[.055,.065,.078])
 return rgb,rgb0
geomData={};ks=[mid,post]
for k in ks:
 P0=D/(tag+'-parts');q=next(x for x in json.load(open(P0/'receipt.json'))['rows']if x['id']==k)
 def rd2(n,t,h,dim=3):
  b=(P0/f'{k}-{n}.bin').read_bytes();assert H(b)==q[h];return np.frombuffer(b,t).reshape(-1,dim)
 X=rd2('source-mm','<f8','sourceMmSHA');Y=rd2('decoded','<f8','decodedSHA');F=rd2('faces','<u4','facesSHA');parent=rd2('parents','<u4','parentSHA',1).ravel()
 A=vn(X,F);B=vn(Y,F);u=X[F];v=Y[F];N0=normalize(np.cross(u[:,1]-u[:,0],u[:,2]-u[:,0]));N1=normalize(np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0]));geomData[k]=(X,Y,F,parent,A,B,N0,N1)
rows=[];wits=[];mont=Image.new('RGB',(3*370,2*340),'white');dr=ImageDraw.Draw(mont)
for vi,(yaw,ix) in enumerate([(45,12),(0,14)]):
 fr=rr['frames'][ix];assert(fr['angle'],fr['yaw'],fr['mode'])==(135,yaw,'candidate');c=fr['camera'];rg=fr['bones'];pose=next(x for x in sr['poses']if x['angle']==135);assert pose['meta']['bones']==rg
 geom={k:(trans(v,rg[k])*S,ff)for k,(v,ff) in bone.items()}
 for a in sr['source']:geom[a['id']]=(rd(R,pose['files'][a['id']],'<f4'),rd(R/'reference',a['files']['faces'],'<u4'))
 geom.update(geom2);geom.update({k:(v[1],v[2])for k,v in geomData.items()})
 roi=(0,0,c['w'],c['h']);ras=[fast(*geom[k],roi,c)for k in names];Z=np.stack([q[1]for q in ras]);ind=Z.argmax(0);valid=np.isfinite(Z.max(0));im=np.array(Image.open(O/f'trap-compare-{ix}.png').convert('RGBA'));assert H(im[::-1].tobytes())==fr['capture']['sha'];shape=ind.shape;assert shape==im.shape[:2]
 gray=im[:,:,:3].astype(float)@np.array([.2126,.7152,.0722]);red=(im[:,:,0]>25)&(im[:,:,0]>im[:,:,1]*1.3)&(im[:,:,0]>im[:,:,2]*1.2)
 lab=np.full(shape+(3,),[17,25,38],'u1');lab[valid]=[90,50,65];lab[(ind<3)&valid]=[225,210,160]
 shade=np.zeros_like(im[:,:,:3]);shade[:]=im[:,:,:3];pic=Image.fromarray(im[:,:,:3]).copy();overlay=ImageDraw.Draw(pic)
 for ki,k in enumerate(ks):
  X,Y,F,pa,A,B,N0,N1=geomData[k];j=names.index(k);front=valid&(ind==j);interior=front&red&(distance_transform_edt(front)>3);f=ras[j][0];bc=ras[j][2];s=np.where(front)
  xv=np.zeros(shape+(3,));yv=xv.copy();n0=xv.copy();n1=xv.copy();q=bc[s];ff=f[s];assert (ff>=0).all()
  xv[s]=np.einsum('ij,ijk->ik',q,X[F[ff]]);yv[s]=np.einsum('ij,ijk->ik',q,Y[F[ff]])
  n0[s]=normalize(np.einsum('ij,ijk->ik',q,A[F[ff]]));n1[s]=normalize(np.einsum('ij,ijk->ik',q,B[F[ff]]))
  rgb,flat=shader(n1[s],yv[s]);pred=np.zeros(shape);plain=np.zeros(shape);pred[s]=rgb@np.array([.2126,.7152,.0722]);plain[s]=flat@np.array([.2126,.7152,.0722]);shade[s]=np.clip(flat,0,255).astype('u1')
  lab[front]=[[242,107,76],[191,73,126]][ki]
  y,x=np.where(interior);err=pred[y,x]-gray[y,x];corr=float(np.corrcoef(pred[y,x],gray[y,x])[0,1])
  row=dict(view=yaw,muscle=k,frontPixels=int(front.sum()),interiorPixels=len(x),shaderCorrelation=corr,shaderAbsMean=float(np.mean(abs(err))),shaderBias=float(np.mean(err)),comparisons=[])
  for step in [2,6,10]:
   allpairs=[]
   for dy,dx in [(0,step),(step,0)]:
    yy,xx=np.where(interior[:shape[0]-dy,:shape[1]-dx]&interior[dy:,dx:])
    y2=yy+dy;x2=xx+dx;v0=n0[yy,xx];v1=n0[y2,x2];u0=n1[yy,xx];u1=n1[y2,x2]
    a=angle(v0,v1);b=angle(u0,u1);ds=np.linalg.norm(xv[yy,xx]-xv[y2,x2],axis=1);dp=np.linalg.norm(yv[yy,xx]-yv[y2,x2],axis=1)/S
    fd0=f[yy,xx];fd1=f[y2,x2];af=angle(N0[fd0],N0[fd1]);bf=angle(N1[fd0],N1[fd1]);dif=gray[y2,x2]-gray[yy,xx];df=pred[y2,x2]-pred[yy,xx];dn=plain[y2,x2]-plain[yy,xx];dt=df-dn
    # Finite local source/pose separation avoids selecting adjacent screen
    # pixels that actually compare two distant/occluding surface sheets.
    keep=(ds>0)&(ds<=max(3.,step*.65))&(dp<=max(3.,step*.65))
    hi=keep&(abs(dif)>=np.quantile(abs(dif[keep]),.9));deform=hi&(b-a>8.)&(abs(dn)>abs(dt));nat=hi&(a>=b-3.);tex=hi&(abs(dt)>abs(dn));local=(hi&(abs(df-dif)<=8))
    allpairs.append(dict(axis=[dy,dx],valid=int(keep.sum()),hi=int(hi.sum()),deform=int(deform.sum()),native=int(nat.sum()),textureDominant=int(tex.sum()),shaderDeltaWithin8=int(local.sum()),threshold=float(np.quantile(abs(dif[keep]),.9)),meanSource=float(np.mean(a[hi])),meanPose=float(np.mean(b[hi])),meanNormalLuma=float(np.mean(abs(dn[hi]))),meanMicroLuma=float(np.mean(abs(dt[hi])))))
    # Narrowly select actual-visible broad normal changes that are also
    # source-relative face-normal excess, without forcing native folds flat.
    good=deform&(bf-af>8.)&(fd0!=fd1)&(np.sign(dn)==np.sign(dif))&(abs(df-dif)<=10)&((xx%3)==0)&((yy%3)==0)
    if step==6:
     for ii in np.flatnonzero(good):
      wits.append(dict(view=yaw,muscle=k,facePair=[int(fd0[ii]),int(fd1[ii])],parentPair=[int(pa[fd0[ii]]),int(pa[fd1[ii]])],pixelPair=[[int(xx[ii]),int(yy[ii])],[int(x2[ii]),int(y2[ii])]],sourceDistanceMm=float(ds[ii]),poseDistanceMm=float(dp[ii]),sourceNormalAngle=float(a[ii]),poseNormalAngle=float(b[ii]),sourceFaceAngle=float(af[ii]),poseFaceAngle=float(bf[ii]),actualLumaDelta=float(dif[ii]),predNormalDelta=float(dn[ii]),predMicroDelta=float(dt[ii]),baryPair=[bc[yy[ii],xx[ii]].tolist(),bc[y2[ii],x2[ii]].tolist()]))
     for ii in np.flatnonzero(deform)[::15]:
      overlay.line([(int(xx[ii]),int(yy[ii])),(int(x2[ii]),int(y2[ii]))],fill=[(255,225,25),(70,220,250)][ki],width=1)
   row['comparisons'].append(dict(step=step,axes=allpairs))
  rows.append(row);print(k,yaw,'r',corr,'err',row['shaderAbsMean'],'comparisons',row['comparisons'],flush=True)
 for j,p in enumerate([Image.fromarray(im[:,:,:3]),pic,Image.fromarray(shade)]):
  p.thumbnail((365,313));mont.paste(p,(j*370,vi*340+22));dr.text((j*370+3,vi*340+3),f'{yaw} {["actual","normal-excess clues","CPU diffuse without micro"][j]}',fill='black')
mont.save(out/'broad-band-0000.jpg',quality=94)
(out/'broad-band-0000.json').write_text(json.dumps(dict(scope=__doc__,tag=tag,rows=rows,witnessCount=len(wits),releaseReady=False),indent=2))
(out/'broad-band-witnesses0000.json.gz').write_bytes(gzip.compress(json.dumps(wits,separators=(',',':')).encode(),mtime=0))
