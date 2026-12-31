"""Same-source crease/excess comparison at the actual standard and zoomed
camera settings. Original source edge angles are separated from new
deformation excess, so natural source ridges are not automatically
treated as defects. CPU front-face visibility is diagnostic, not release."""
from pathlib import Path
import sys,json,gzip,hashlib,numpy as np,os
root=Path('../grid2330/combined-actual');out=Path(os.environ.get('QA_CLOSE_OUT','../grid2330/close-seam'));out.mkdir(parents=True,exist_ok=True)
src=Path('research/20261231-2130/alpha5-projection2130.py').read_text().split("tag0=")[0]
src=src.replace("O=Path('../actual-shared-h6-webkit2130')",f"O=Path({str(root)!r})").replace("P=Path('../grid1400/actual-shared-h6-2100')","P=Path('../grid2330/combined-payload')").replace("G=Path('../grid2130')","G=Path('../grid2330')")
exec(compile(src,'projection-setup','exec'))
tags=sys.argv[1:] or ['direct-residual-post2300','direct-combined-crease2300','direct-combined-post-crease2300']
views=[('315',0,(285,55,535,340)),('270',2,(215,40,580,380)),('45',4,(270,70,570,340)),('0',6,(250,55,550,340)),('45close',11,(0,0,740,620)),('0close',13,(0,0,740,620))]
def mesh(tag,k):
 P0=D/(tag+'-parts');r=next(x for x in json.load(open(P0/'receipt.json'))['rows']if x['id']==k)
 def read(n,t,h,dim=3):
  b=(P0/f'{k}-{n}.bin').read_bytes();assert H(b)==r[h];return np.frombuffer(b,t).reshape(-1,dim)
 return read('source-mm','<f8','sourceMmSHA'),read('decoded','<f8','decodedSHA'),read('faces','<u4','facesSHA'),read('parents','<u4','parentSHA',1).ravel()
def nrm(V,F):
 t=V[F];a=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);return a/np.linalg.norm(a,axis=1)[:,None]
rows=[];allW=[]
for tag in tags:
 data={k:mesh(tag,k)for k in [mid,post]};visibility={k:np.zeros(len(data[k][2]),np.uint8)for k in data};visibleByView={k:{}for k in data};proxy=[]
 for vi,(label,ix,roi) in enumerate(views):
  f=rr['frames'][ix];assert f['angle']==135 and f['mode']==('joint'if vi<4 else 'creaseBase');c=f['camera'];rg=f['bones'];pose=next(x for x in sr['poses']if x['angle']==135);assert pose['meta']['bones']==rg
  geom={k:(trans(v,rg[k])*S,ff)for k,(v,ff) in bone.items()}
  for x in sr['source']:geom[x['id']]=(rd(R,pose['files'][x['id']],'<f4'),rd(R/'reference',x['files']['faces'],'<u4'))
  geom.update(geom2);geom.update({k:(data[k][1],data[k][2])for k in data});ras=[fast(*geom[k],roi,c)for k in names];Z=np.stack([q[1]for q in ras]);ind=Z.argmax(0);valid=np.isfinite(Z.max(0));x0,y0,x1,y1=roi
  proxy.append(dict(view=label,boneProxy=int(((ind<3)&valid).sum()),foreground=int(valid.sum()),tipX=int(max(np.flatnonzero(valid.any(0)),default=-1)+x0)))
  for k in data:
   i=names.index(k);mask=valid&(ind==i);face=ras[i][0][mask];assert (face>=0).all();uniq=np.unique(face);visibility[k][uniq]|=(1<<vi);visibleByView[k][label]=len(uniq)
  del ras,Z,ind,valid
 for k,(X,Y,F,pa) in data.items():
  E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);ids=np.repeat(np.arange(len(F)),3);ii=np.lexsort((E[:,1],E[:,0]));E=E[ii];ids=ids[ii];assert np.array_equal(E[::2],E[1::2]);edge=E[::2];adj=np.c_[ids[::2],ids[1::2]];same=pa[adj[:,0]]==pa[adj[:,1]]
  def angle(V):
   N=nrm(V,F);return np.rad2deg(np.arccos(np.clip(np.einsum('ij,ij->i',N[adj[:,0]],N[adj[:,1]]),-1,1)))
  source=angle(X);a=angle(Y);assert source[same].max(initial=0)<.001
  excess=np.where(same,a,a-source);vis=visibility[k][adj[:,0]]|visibility[k][adj[:,1]];L=np.linalg.norm(X[edge[:,0]]-X[edge[:,1]],axis=1);close=(vis&48)!=0;standard=(vis&15)!=0
  def stats(mask):
   return dict(edges=int(mask.sum()),maxExcess=float(excess[mask].max(initial=0)),maxActual=float(a[mask].max(initial=0)),thresholds={str(t):dict(count=int((mask&(excess>t)).sum()),lengthMm=float(L[mask&(excess>t)].sum()))for t in [15,30,45,60,90]})
  q=dict(tag=tag,muscle=k,visibleFaces=visibleByView[k],sameCameraProxy=proxy,standardWithin=stats(standard&same),closeWithin=stats(close&same),standardSourceEdgeExcess=stats(standard&~same),closeSourceEdgeExcess=stats(close&~same));rows.append(q);print(tag,k,'close intra',q['closeWithin'],'close source-edge excess',q['closeSourceEdgeExcess'],flush=True)
  # Keep all visible strong excess clues, with exact original edge/parent IDs.
  for j in np.flatnonzero((vis>0)&(excess>15)):
   allW.append(dict(tag=tag,muscle=k,edge=list(map(int,edge[j])),adjacentFaces=list(map(int,adj[j])),parents=list(map(int,pa[adj[j]])),sameParent=bool(same[j]),sourceMidMm=X[edge[j]].mean(0).tolist(),poseMidMm=(Y[edge[j]].mean(0)/S).tolist(),sourceDihedralDeg=float(source[j]),dihedralDeg=float(a[j]),excessDeg=float(excess[j]),sourceLengthMm=float(L[j]),viewBits=int(vis[j]),views=[views[i][0]for i in range(len(views))if vis[j]&(1<<i)]))
(out/'close-seam-visible2330.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
(out/'close-seam-witnesses2330.json.gz').write_bytes(gzip.compress(json.dumps(allW,separators=(',',':')).encode(),mtime=0))
