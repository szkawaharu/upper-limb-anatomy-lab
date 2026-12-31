"""Attribute intra-original-parent chart creases to the same measured
camera CPU front layer. A visible face is a diagnostic clue only; actual
screen, exact contacts, anatomy and real devices remain separate gates."""
from pathlib import Path
import sys,json,gzip,hashlib,numpy as np,os
root=Path('../grid2300/wide-actual');out=Path(os.environ.get('QA_CREASE_OUT','../grid2300'));out.mkdir(parents=True,exist_ok=True)
src=Path('research/20261231-2130/alpha5-projection2130.py').read_text().split("tag0=")[0]
src=src.replace("O=Path('../actual-shared-h6-webkit2130')",f"O=Path({str(root)!r})").replace("P=Path('../grid1400/actual-shared-h6-2100')","P=Path('../grid2300/wide-payload')").replace("G=Path('../grid2130')","G=Path('../grid2300')")
exec(compile(src,'projection-setup','exec'))
tags=sys.argv[1:] or ['mid-contact-alpha-polish2130-5','direct-guided-wide-mid-feedback2230'];views=[(315,0,(285,55,535,340)),(270,2,(215,40,580,380)),(45,4,(270,70,570,340)),(0,6,(250,55,550,340))]
def mesh(tag,k):
 P0=D/(tag+'-parts');r=next(x for x in json.load(open(P0/'receipt.json'))['rows']if x['id']==k)
 def read(n,t,h,dim=3):
  b=(P0/f'{k}-{n}.bin').read_bytes();assert H(b)==r[h];return np.frombuffer(b,t).reshape(-1,dim)
 return read('source-mm','<f8','sourceMmSHA'),read('decoded','<f8','decodedSHA'),read('faces','<u4','facesSHA'),read('parents','<u4','parentSHA',1).ravel()
def nrm(V,F):
 t=V[F];a=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);return a/np.linalg.norm(a,axis=1)[:,None]
rows=[];allW=[];M=Image.new('RGB',(len(tags)*350,4*280),'white');dr=ImageDraw.Draw(M)
for tagIndex,tag in enumerate(tags):
 data={k:mesh(tag,k)for k in [mid,post]};visibility={k:np.zeros(len(data[k][2]),np.uint8)for k in data};visibleByView={k:{}for k in data};proxy=[]
 for vi,(yaw,ix,roi) in enumerate(views):
  f=rr['frames'][ix];assert(f['angle'],f['yaw'],f['mode'])==(135,yaw,'joint');c=f['camera'];rg=f['bones'];pose=next(x for x in sr['poses']if x['angle']==135);assert pose['meta']['bones']==rg
  geom={k:(trans(v,rg[k])*S,ff)for k,(v,ff) in bone.items()}
  for x in sr['source']:geom[x['id']]=(rd(R,pose['files'][x['id']],'<f4'),rd(R/'reference',x['files']['faces'],'<u4'))
  geom.update(geom2);geom.update({k:(data[k][1],data[k][2])for k in data});ras=[fast(*geom[k],roi,c)for k in names];Z=np.stack([q[1]for q in ras]);ind=Z.argmax(0);valid=np.isfinite(Z.max(0));x0,y0,x1,y1=roi
  proxy.append(dict(yaw=yaw,boneProxy=int(((ind<3)&valid).sum()),foreground=int(valid.sum()),tipX=int(max(np.flatnonzero(valid.any(0)),default=-1)+x0)))
  img=np.full(ind.shape+(3,),[17,25,38],'u1');img[valid]=np.array([[232,204,144],[239,232,176],[211,173,114]]+[[125,63,80]]*17,'u1')[ind[valid]]
  for k in data:
   id0=names.index(k);mask=valid&(ind==id0);face=ras[id0][0][mask];assert (face>=0).all();uniq=np.unique(face);visibility[k][uniq]|=(1<<vi);visibleByView[k][yaw]=len(uniq);img[mask]=[235,107,76]if k==mid else [184,77,130]
  im=Image.fromarray(img).convert('RGB');im.thumbnail((340,260));M.paste(im,(tagIndex*350,vi*280+20));dr.text((tagIndex*350+3,vi*280+3),f'{yaw} {tag[:24]}',fill='black')
 for k,(X,Y,F,pa) in data.items():
  E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);ids=np.repeat(np.arange(len(F)),3);ii=np.lexsort((E[:,1],E[:,0]));E=E[ii];ids=ids[ii];assert np.array_equal(E[::2],E[1::2]);edge=E[::2];adj=np.c_[ids[::2],ids[1::2]];same=pa[adj[:,0]]==pa[adj[:,1]]
  N=nrm(Y,F);cos=np.clip(np.einsum('ij,ij->i',N[adj[:,0]],N[adj[:,1]]),-1,1);a=np.rad2deg(np.arccos(cos));vis=visibility[k][adj[:,0]]|visibility[k][adj[:,1]];L=np.linalg.norm(X[edge[:,0]]-X[edge[:,1]],axis=1);sel=same&(vis>0)
  q=dict(tag=tag,muscle=k,visibleFaceCounts=visibleByView[k],sameCameraProxy=proxy,visibleWithinParentEdges=int(sel.sum()),visibleMax=float(a[sel].max(initial=0)),visibleThresholds={str(t):dict(count=int((sel&(a>t)).sum()),lengthMm=float(L[sel&(a>t)].sum()),perView={str(views[j][0]):int((same&(a>t)&((vis&(1<<j))!=0)).sum())for j in range(4)})for t in [15,30,45,60,90]})
  rows.append(q);print(tag,k,q,flush=True)
  for j in np.flatnonzero(sel&(a>30)):
   allW.append(dict(tag=tag,muscle=k,edge=list(map(int,edge[j])),adjacentFaces=list(map(int,adj[j])),parent=int(pa[adj[j,0]]),sourceMidMm=X[edge[j]].mean(0).tolist(),poseMidMm=(Y[edge[j]].mean(0)/S).tolist(),dihedralDeg=float(a[j]),sourceLengthMm=float(L[j]),viewBits=int(vis[j]),views=[views[i][0]for i in range(4)if vis[j]&(1<<i)]))
M.save(out/'crease-visible-proxy2300.jpg',quality=91)
(out/'crease-visible2300.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
(out/'crease-visible-witnesses2300.json.gz').write_bytes(gzip.compress(json.dumps(allW,separators=(',',':')).encode(),mtime=0))
